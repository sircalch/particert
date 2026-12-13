//! Splitting of touching particles: exact Euclidean distance transform,
//! marker selection with a neck test, and marker-controlled watershed.
//!
//! Two distance maxima belong to different particles when the narrowest
//! point of the straight path between them (the "neck") is clearly thinner
//! than the smaller of the two particles: neck < `neck_ratio` * min(r_i, r_j).
//! Touching or moderately overlapping round particles have a thin neck;
//! an elongated single particle keeps a wide neck along its ridge and is
//! not cut.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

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
    const INF: f64 = 1e20;
    let mut g: Vec<f64> = mask.iter().map(|&m| if m { INF } else { 0.0 }).collect();
    let mut col = vec![0f64; h];
    let mut tmp = vec![0f64; h];
    for x in 0..w {
        for y in 0..h {
            col[y] = g[y * w + x];
        }
        dt1d(&col, &mut tmp);
        for y in 0..h {
            g[y * w + x] = tmp[y];
        }
    }
    let mut row = vec![0f64; w];
    let mut out = vec![0f64; w];
    for y in 0..h {
        row.copy_from_slice(&g[y * w..(y + 1) * w]);
        dt1d(&row, &mut out);
        for x in 0..w {
            g[y * w + x] = out[x].sqrt();
        }
    }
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

/// Minimum of the distance map along the straight segment a -> b.
fn neck(d: &[f64], w: usize, a: usize, b: usize) -> f64 {
    let (ax, ay, bx, by) = (
        (a % w) as f64,
        (a / w) as f64,
        (b % w) as f64,
        (b / w) as f64,
    );
    let steps = ((bx - ax).abs().max((by - ay).abs()).ceil() as usize).max(1);
    (0..=steps)
        .map(|s| {
            let t = s as f64 / steps as f64;
            let (x, y) = (
                (ax + t * (bx - ax)).round() as usize,
                (ay + t * (by - ay)).round() as usize,
            );
            d[y * w + x]
        })
        .fold(f64::INFINITY, f64::min)
}

/// Split one binary mask into particles. Returns (labels, count).
pub fn split(
    mask: &[bool],
    w: usize,
    h: usize,
    neck_ratio: f64,
    min_radius: f64,
) -> (Vec<u32>, usize) {
    let d = edt(mask, w, h);
    // Local maxima (plateau-tolerant: >= all 8 neighbours).
    let mut maxima: Vec<usize> = Vec::new();
    for y in 0..h {
        for x in 0..w {
            let i = y * w + x;
            if !mask[i] || d[i] < min_radius {
                continue;
            }
            let mut is_max = true;
            'n: for dy in -1i64..=1 {
                for dx in -1i64..=1 {
                    let (nx, ny) = (x as i64 + dx, y as i64 + dy);
                    if (dx == 0 && dy == 0) || nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64
                    {
                        continue;
                    }
                    if d[ny as usize * w + nx as usize] > d[i] {
                        is_max = false;
                        break 'n;
                    }
                }
            }
            if is_max {
                maxima.push(i);
            }
        }
    }
    maxima.sort_by(|&a, &b| d[b].partial_cmp(&d[a]).unwrap().then(a.cmp(&b)));
    // Accept a maximum as a new marker only if it is separated by a thin
    // neck from every accepted marker it could belong to.
    let mut markers: Vec<usize> = Vec::new();
    for &m in &maxima {
        let rm = d[m];
        let same = markers
            .iter()
            .any(|&k| neck(&d, w, m, k) >= neck_ratio * rm.min(d[k]));
        if !same {
            markers.push(m);
        }
    }
    // Marker-controlled watershed on -distance, restricted to the mask.
    let mut labels = vec![0u32; w * h];
    let mut heap = BinaryHeap::new();
    for (k, &m) in markers.iter().enumerate() {
        labels[m] = k as u32 + 1;
        heap.push(Item(d[m], m));
    }
    while let Some(Item(_, i)) = heap.pop() {
        let (x, y) = ((i % w) as i64, (i / w) as i64);
        for dy in -1..=1i64 {
            for dx in -1..=1i64 {
                let (nx, ny) = (x + dx, y + dy);
                if (dx == 0 && dy == 0) || nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64 {
                    continue;
                }
                let j = ny as usize * w + nx as usize;
                if mask[j] && labels[j] == 0 {
                    labels[j] = labels[i];
                    heap.push(Item(d[j], j));
                }
            }
        }
    }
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
}
