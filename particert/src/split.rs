//! Splitting of touching particles: exact Euclidean distance transform,
//! marker selection with a neck test, and marker-controlled watershed.
//!
//! Two distance maxima belong to different particles when the narrowest
//! point of the straight path between them (the "neck") is clearly thinner
//! than the smaller of the two particles: neck < `neck_ratio` * min(r_i, r_j).
//! Touching or moderately overlapping round particles have a thin neck;
//! an elongated single particle keeps a wide neck along its ridge and is
//! not cut. In a thin rod the ridge of the distance map is only a few
//! pixels high and digitisation dips it by up to a pixel, which the ratio
//! alone would read as a neck: in a convex, elongated object (a rod seen
//! side-on) a neck must also be at least ROD_DIP_PX below the radius.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// Rod-like object: solidity (pixels / lattice points of the convex hull)
/// at least ROD_SOLIDITY and Feret max / Feret min at least ROD_ELONGATION.
const ROD_SOLIDITY: f64 = 0.95;
const ROD_ELONGATION: f64 = 2.0;
/// In a rod-like object a neck must be this much thinner than the smaller
/// radius (digitisation of the ridge).
const ROD_DIP_PX: f64 = 1.0;

/// Whether each 8-connected component (index = label) is rod-like.
fn rod_like(labels: &[u32], n: usize, w: usize) -> Vec<bool> {
    let mut pts: Vec<Vec<(i64, i64)>> = vec![Vec::new(); n + 1];
    for (i, &l) in labels.iter().enumerate() {
        if l > 0 {
            pts[l as usize].push(((i % w) as i64, (i / w) as i64));
        }
    }
    pts.into_iter()
        .map(|p| {
            if p.len() < 6 {
                return false;
            }
            let count = p.len() as f64;
            let hull = crate::measure::convex_hull(p);
            if hull.len() < 3 {
                return false;
            }
            let solid = count / crate::measure::hull_lattice_points(&hull);
            let fmin = crate::measure::feret_min(&hull);
            solid >= ROD_SOLIDITY
                && fmin > 0.0
                && crate::measure::feret_max(&hull) / fmin >= ROD_ELONGATION
        })
        .collect()
}

/// 1-D squared distance transform (Felzenszwalb & Huttenlocher).
// Index loops over several arrays at once read better than zipped iterators.
#[allow(clippy::needless_range_loop)]
fn dt1d(f: &[f64], out: &mut [f64]) {
    let n = f.len();
    let mut v = vec![0usize; n];
    let mut z = vec![0f64; n + 1];
    let mut k = 0usize;
    z[0] = f64::NEG_INFINITY;
    z[1] = f64::INFINITY;
    for q in 1..n {
        loop {
            let p = v[k];
            let s =
                ((f[q] + (q * q) as f64) - (f[p] + (p * p) as f64)) / (2.0 * (q as f64 - p as f64));
            if s <= z[k] && k > 0 {
                k -= 1;
                continue;
            }
            k += 1;
            v[k] = q;
            z[k] = s;
            z[k + 1] = f64::INFINITY;
            break;
        }
    }
    k = 0;
    for q in 0..n {
        while z[k + 1] < q as f64 {
            k += 1;
        }
        let p = v[k];
        out[q] = (q as f64 - p as f64).powi(2) + f[p];
    }
}

/// Exact Euclidean distance from each foreground pixel to the nearest
/// background pixel (pixels outside the image count as foreground, so
/// border particles are not shrunk artificially).
pub fn edt(mask: &[bool], w: usize, h: usize) -> Vec<f64> {
    use rayon::prelude::*;
    const INF: f64 = 1e20;
    // Column pass into a column-major buffer, then the row pass; columns
    // and rows are independent, so both run in parallel (same arithmetic as
    // the sequential passes).
    let mut cols = vec![0f64; w * h];
    cols.par_chunks_mut(h).enumerate().for_each(|(x, out)| {
        let col: Vec<f64> = (0..h)
            .map(|y| if mask[y * w + x] { INF } else { 0.0 })
            .collect();
        dt1d(&col, out);
    });
    let mut g = vec![0f64; w * h];
    g.par_chunks_mut(w).enumerate().for_each(|(y, out)| {
        let row: Vec<f64> = (0..w).map(|x| cols[x * h + y]).collect();
        dt1d(&row, out);
        for v in out.iter_mut() {
            *v = v.sqrt();
        }
    });
    g
}

#[derive(PartialEq)]
struct Item(f64, usize);
impl Eq for Item {}
impl PartialOrd for Item {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Item {
    fn cmp(&self, o: &Self) -> Ordering {
        self.0
            .partial_cmp(&o.0)
            .unwrap_or(Ordering::Equal)
            .then(o.1.cmp(&self.1))
    }
}

/// Whether the distance map stays >= `thr` at every sample of the straight
/// segment a -> b (the minimum along it, the "neck", is >= `thr`). Stops at
/// the first sample below `thr`.
fn neck_at_least(d: &[f64], w: usize, a: usize, b: usize, thr: f64) -> bool {
    let (ax, ay, bx, by) = (
        (a % w) as f64,
        (a / w) as f64,
        (b % w) as f64,
        (b / w) as f64,
    );
    let steps = ((bx - ax).abs().max((by - ay).abs()).ceil() as usize).max(1);
    (0..=steps).all(|s| {
        let t = s as f64 / steps as f64;
        let (x, y) = (
            (ax + t * (bx - ax)).round() as usize,
            (ay + t * (by - ay)).round() as usize,
        );
        d[y * w + x] >= thr
    })
}

/// Accept a maximum (in decreasing distance order) as a new marker only if
/// it is separated by a thin neck from every accepted marker.
///
/// With `by_component` and a positive threshold only markers in the same
/// 8-connected component are tested: the sampled segment is an 8-connected
/// chain, so between components it crosses background (distance 0) and the
/// test fails anyway. Same markers as the exhaustive search, much faster on
/// images with thousands of maxima.
fn select_markers(
    mask: &[bool],
    d: &[f64],
    w: usize,
    h: usize,
    maxima: &[usize],
    neck_ratio: f64,
    by_component: bool,
) -> Vec<usize> {
    let labels = crate::segment::label(mask, w, h);
    let rod = rod_like(&labels.0, labels.1, w);
    let comp = if by_component && neck_ratio > 0.0 {
        Some(&labels)
    } else {
        None
    };
    let mut by_comp: Vec<Vec<usize>> = vec![Vec::new(); comp.as_ref().map_or(1, |c| c.1 + 1)];
    let mut markers = Vec::new();
    for &m in maxima {
        let rm = d[m];
        let c = comp.map_or(0, |c| c.0[m] as usize);
        let is_rod = rod[labels.0[m] as usize];
        let same = by_comp[c].iter().any(|&k| {
            let r = rm.min(d[k]);
            // A positive threshold, so that the test never passes through
            // the background (distance 0) between components.
            let thr = if is_rod && r > ROD_DIP_PX {
                (neck_ratio * r).min(r - ROD_DIP_PX)
            } else {
                neck_ratio * r
            };
            neck_at_least(d, w, m, k, thr)
        });
        if !same {
            markers.push(m);
            by_comp[c].push(m);
        }
    }
    markers
}

/// Marker-controlled watershed on -distance, restricted to the mask: pixels
/// are taken in decreasing distance, ties by smaller index, and each passes
/// its label to unlabelled mask neighbours.
///
/// The distances are square roots of whole numbers (squared pixel
/// distances), so "decreasing distance, then smaller index" is the order of
/// the integer key (squared distance << 32) | (u32::MAX - index): a heap on
/// that key pops exactly the sequence of a heap on (distance, index), with
/// cheap integer comparisons. Images too large for the packed key use the
/// (distance, index) heap.
fn watershed(mask: &[bool], d: &[f64], w: usize, h: usize, markers: &[usize], labels: &mut [u32]) {
    let dmax = d.iter().copied().fold(0.0, f64::max);
    let neighbours = |i: usize, f: &mut dyn FnMut(usize)| {
        let (x, y) = (i % w, i / w);
        let (ylo, yhi) = (y.saturating_sub(1), (y + 1).min(h - 1));
        let (xlo, xhi) = (x.saturating_sub(1), (x + 1).min(w - 1));
        for ny in ylo..=yhi {
            for nx in xlo..=xhi {
                let j = ny * w + nx;
                if j != i {
                    f(j);
                }
            }
        }
    };
    if dmax * dmax >= (1u64 << 31) as f64 || w * h >= (1usize << 32) {
        let mut heap = BinaryHeap::new();
        for &m in markers {
            heap.push(Item(d[m], m));
        }
        while let Some(Item(_, i)) = heap.pop() {
            let li = labels[i];
            neighbours(i, &mut |j| {
                if mask[j] && labels[j] == 0 {
                    labels[j] = li;
                    heap.push(Item(d[j], j));
                }
            });
        }
        return;
    }
    let key = |i: usize| (((d[i] * d[i]).round() as u64) << 32) | (u32::MAX as u64 - i as u64);
    let mut heap: BinaryHeap<u64> = BinaryHeap::with_capacity(markers.len() * 4);
    for &m in markers {
        heap.push(key(m));
    }
    while let Some(k) = heap.pop() {
        let i = (u32::MAX as u64 - (k & u32::MAX as u64)) as usize;
        let li = labels[i];
        neighbours(i, &mut |j| {
            if mask[j] && labels[j] == 0 {
                labels[j] = li;
                heap.push(key(j));
            }
        });
    }
}

/// Split one binary mask into particles. Returns (labels, count).
pub fn split(
    mask: &[bool],
    w: usize,
    h: usize,
    neck_ratio: f64,
    min_radius: f64,
) -> (Vec<u32>, usize) {
    let d = crate::prof::time("split: edt", || edt(mask, w, h));
    // Local maxima (plateau-tolerant: >= all 8 neighbours), rows in
    // parallel, collected in raster order.
    use rayon::prelude::*;
    let mut maxima: Vec<usize> = (0..h)
        .into_par_iter()
        .flat_map_iter(|y| {
            let d = &d;
            (0..w).filter_map(move |x| {
                let i = y * w + x;
                if !mask[i] || d[i] < min_radius {
                    return None;
                }
                let (ylo, yhi) = (y.saturating_sub(1), (y + 1).min(h - 1));
                let (xlo, xhi) = (x.saturating_sub(1), (x + 1).min(w - 1));
                let is_max = (ylo..=yhi).all(|ny| (xlo..=xhi).all(|nx| d[ny * w + nx] <= d[i]));
                is_max.then_some(i)
            })
        })
        .collect();
    maxima.sort_by(|&a, &b| d[b].partial_cmp(&d[a]).unwrap().then(a.cmp(&b)));
    // Accept a maximum as a new marker only if it is separated by a thin
    // neck from every accepted marker it could belong to.
    let markers = crate::prof::time("split: markers", || {
        select_markers(mask, &d, w, h, &maxima, neck_ratio, true)
    });
    // Marker-controlled watershed on -distance, restricted to the mask.
    let t_ws = std::time::Instant::now();
    let mut labels = vec![0u32; w * h];
    for (k, &m) in markers.iter().enumerate() {
        labels[m] = k as u32 + 1;
    }
    watershed(mask, &d, w, h, &markers, &mut labels);
    crate::prof::add("split: watershed", t_ws.elapsed().as_secs_f64());
    // Foreground pieces without a marker (too thin) keep their own label.
    let mut n = markers.len() as u32;
    let mut stack = Vec::new();
    for s in 0..w * h {
        if mask[s] && labels[s] == 0 {
            n += 1;
            labels[s] = n;
            stack.push(s);
            while let Some(i) = stack.pop() {
                let (x, y) = ((i % w) as i64, (i / w) as i64);
                for dy in -1..=1i64 {
                    for dx in -1..=1i64 {
                        let (nx, ny) = (x + dx, y + dy);
                        if nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64 {
                            continue;
                        }
                        let j = ny as usize * w + nx as usize;
                        if mask[j] && labels[j] == 0 {
                            labels[j] = n;
                            stack.push(j);
                        }
                    }
                }
            }
        }
    }
    (labels, n as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn disks(w: usize, h: usize, c: &[(f64, f64, f64)]) -> Vec<bool> {
        (0..w * h)
            .map(|i| {
                let (x, y) = ((i % w) as f64, (i / w) as f64);
                c.iter()
                    .any(|&(cx, cy, r)| (x - cx).powi(2) + (y - cy).powi(2) <= r * r)
            })
            .collect()
    }

    #[test]
    fn edt_of_disk_centre() {
        let m = disks(61, 61, &[(30.0, 30.0, 20.0)]);
        let d = edt(&m, 61, 61);
        assert!((d[30 * 61 + 30] - 21.0).abs() < 1.01);
    }

    #[test]
    fn splits_touching_pair_keeps_single_and_ellipse() {
        let (w, h) = (160, 80);
        let pair = disks(w, h, &[(50.0, 40.0, 18.0), (84.0, 40.0, 18.0)]);
        for nr in [0.75, 0.85, 0.95] {
            assert_eq!(split(&pair, w, h, nr, 2.0).1, 2);
        }
        let single = disks(w, h, &[(80.0, 40.0, 25.0)]);
        assert_eq!(split(&single, w, h, 0.75, 2.0).1, 1);
        let ellipse: Vec<bool> = (0..w * h)
            .map(|i| {
                let (x, y) = ((i % w) as f64 - 80.0, (i / w) as f64 - 40.0);
                (x / 50.0).powi(2) + (y / 14.0).powi(2) <= 1.0
            })
            .collect();
        for nr in [0.75, 0.85, 0.95] {
            assert_eq!(split(&ellipse, w, h, nr, 2.0).1, 1, "ellipse split at {nr}");
        }
    }

    #[test]
    fn component_restricted_markers_match_exhaustive_search() {
        // Random textured masks (thresholded smoothed noise): many
        // components and maxima. The fast search must pick the same markers.
        let mut rng = crate::stats::Rng::new(11);
        for case in 0..6 {
            let (w, h): (usize, usize) = (96, 80);
            let raw: Vec<f64> = (0..w * h)
                .map(|_| (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64)
                .collect();
            let mut sm = raw.clone();
            for _ in 0..3 {
                sm = (0..w * h)
                    .map(|i| {
                        let (x, y) = (i % w, i / w);
                        let (mut s, mut c) = (0.0, 0.0);
                        for yy in y.saturating_sub(2)..=(y + 2).min(h - 1) {
                            for xx in x.saturating_sub(2)..=(x + 2).min(w - 1) {
                                s += sm[yy * w + xx];
                                c += 1.0;
                            }
                        }
                        s / c
                    })
                    .collect();
            }
            let mask: Vec<bool> = sm.iter().map(|&v| v > 0.5).collect();
            let d = edt(&mask, w, h);
            let mut maxima: Vec<usize> = (0..w * h).filter(|&i| mask[i] && d[i] >= 1.0).collect();
            maxima.sort_by(|&a, &b| d[b].partial_cmp(&d[a]).unwrap().then(a.cmp(&b)));
            for &nr in &[0.0, 0.5, 0.85, 0.95] {
                let fast = select_markers(&mask, &d, w, h, &maxima, nr, true);
                let slow = select_markers(&mask, &d, w, h, &maxima, nr, false);
                assert_eq!(fast, slow, "case {case}, neck ratio {nr}");
            }
        }
    }
    #[test]
    fn bucket_watershed_matches_heap_order() {
        // Random textured masks with random markers: the bucket queue must
        // reproduce the binary-heap labelling exactly.
        let mut rng = crate::stats::Rng::new(5);
        for case in 0..8 {
            let (w, h): (usize, usize) = (90, 70);
            let mut sm: Vec<f64> = (0..w * h)
                .map(|_| (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64)
                .collect();
            for _ in 0..3 {
                sm = (0..w * h)
                    .map(|i| {
                        let (x, y) = (i % w, i / w);
                        let (mut s, mut c) = (0.0, 0.0);
                        for yy in y.saturating_sub(2)..=(y + 2).min(h - 1) {
                            for xx in x.saturating_sub(2)..=(x + 2).min(w - 1) {
                                s += sm[yy * w + xx];
                                c += 1.0;
                            }
                        }
                        s / c
                    })
                    .collect();
            }
            let mask: Vec<bool> = sm.iter().map(|&v| v > 0.5).collect();
            let d = edt(&mask, w, h);
            let fg: Vec<usize> = (0..w * h).filter(|&i| mask[i]).collect();
            if fg.is_empty() {
                continue;
            }
            let markers: Vec<usize> = (0..12).map(|_| fg[rng.below(fg.len())]).collect();
            let mut markers2 = markers.clone();
            markers2.dedup();
            let init = |lab: &mut Vec<u32>| {
                for (k, &m) in markers2.iter().enumerate() {
                    lab[m] = k as u32 + 1;
                }
            };
            let mut a = vec![0u32; w * h];
            init(&mut a);
            watershed(&mask, &d, w, h, &markers2, &mut a);
            let mut b = vec![0u32; w * h];
            init(&mut b);
            let mut heap = BinaryHeap::new();
            for &m in &markers2 {
                heap.push(Item(d[m], m));
            }
            while let Some(Item(_, i)) = heap.pop() {
                let (x, y) = ((i % w) as i64, (i / w) as i64);
                for dy in -1..=1i64 {
                    for dx in -1..=1i64 {
                        let (nx, ny) = (x + dx, y + dy);
                        if (dx == 0 && dy == 0)
                            || nx < 0
                            || ny < 0
                            || nx >= w as i64
                            || ny >= h as i64
                        {
                            continue;
                        }
                        let j = ny as usize * w + nx as usize;
                        if mask[j] && b[j] == 0 {
                            b[j] = b[i];
                            heap.push(Item(d[j], j));
                        }
                    }
                }
            }
            assert_eq!(a, b, "case {case}");
        }
    }
}
