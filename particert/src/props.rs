//! Property and metamorphic tests: invariants that must hold for many
//! random inputs, not just for hand-picked cases.

use crate::analysis::{analyze_paths, Params, Polarity};
use crate::measure::{convex_hull, measure};
use crate::segment::label;
use crate::split::edt;
use crate::stats::{self, Rng};
use crate::testutil::{render, tmpdir, unif, write, Scene};

#[test]
fn digital_disks_measure_their_radius() {
    let mut rng = Rng::new(3);
    for _ in 0..300 {
        let r = 3.0 + 57.0 * unif(&mut rng);
        let (w, h) = ((2.0 * r) as usize + 12, (2.0 * r) as usize + 12);
        let (cx, cy) = (
            w as f64 / 2.0 + unif(&mut rng) - 0.5,
            h as f64 / 2.0 + unif(&mut rng) - 0.5,
        );
        let m: Vec<bool> = (0..w * h)
            .map(|i| ((i % w) as f64 - cx).hypot((i / w) as f64 - cy) <= r)
            .collect();
        let (lab, n) = label(&m, w, h);
        let p = measure(&lab, w, h, n, 1);
        assert_eq!(p.len(), 1, "r = {r}");
        let p = &p[0];
        assert!(
            (p.ecd_px - 2.0 * r).abs() < 0.6 + 0.005 * r,
            "r = {r}: ecd {}",
            p.ecd_px
        );
        assert!(p.solidity > 0.985, "r = {r}: solidity {}", p.solidity);
        assert!(
            (p.feret_max_px - 2.0 * r).abs() < 1.6,
            "r = {r}: feret max {}",
            p.feret_max_px
        );
        assert!(
            (p.feret_min_px - 2.0 * r).abs() < 1.6,
            "r = {r}: feret min {}",
            p.feret_min_px
        );
        assert!(p.feret_min_px <= p.feret_max_px + 1e-9);
        assert!(!p.touches_edge);
    }
}

#[test]
fn convex_hull_contains_every_point() {
    let mut rng = Rng::new(5);
    for _ in 0..500 {
        let n = 1 + rng.below(60);
        let pts: Vec<(i64, i64)> = (0..n)
            .map(|_| (rng.below(40) as i64 - 20, rng.below(40) as i64 - 20))
            .collect();
        let hull = convex_hull(pts.clone());
        if hull.len() < 3 {
            continue;
        }
        for &p in &pts {
            for i in 0..hull.len() {
                let (a, b) = (hull[i], hull[(i + 1) % hull.len()]);
                let cross = (b.0 - a.0) * (p.1 - a.1) - (b.1 - a.1) * (p.0 - a.0);
                assert!(cross >= 0, "point {p:?} outside hull {hull:?}");
            }
        }
    }
}

#[test]
fn edt_matches_brute_force() {
    let mut rng = Rng::new(9);
    for _ in 0..40 {
        let (w, h) = (5 + rng.below(20), 5 + rng.below(20));
        let m: Vec<bool> = (0..w * h).map(|_| rng.below(10) < 7).collect();
        let d = edt(&m, w, h);
        for i in 0..w * h {
            if !m[i] {
                assert_eq!(d[i], 0.0);
                continue;
            }
            let (x, y) = ((i % w) as f64, (i / w) as f64);
            let best = (0..w * h)
                .filter(|&j| !m[j])
                .map(|j| ((j % w) as f64 - x).hypot((j / w) as f64 - y))
                .fold(1e20, f64::min);
            assert!(
                (d[i] - best).abs() < 1e-9 || best >= 1e19,
                "edt {} vs {best}",
                d[i]
            );
        }
    }
}

#[test]
fn quantiles_are_monotonic_and_bounded() {
    let mut rng = Rng::new(11);
    for _ in 0..200 {
        let v: Vec<f64> = (0..1 + rng.below(50))
            .map(|_| unif(&mut rng) * 100.0)
            .collect();
        let s = stats::sorted(&v);
        let mut last = f64::NEG_INFINITY;
        for k in 0..=20 {
            let q = stats::quantile_sorted(&s, k as f64 / 20.0);
            assert!(q >= last - 1e-12 && q >= s[0] - 1e-12 && q <= s[s.len() - 1] + 1e-12);
            last = q;
        }
    }
}

#[test]
fn student_t_decreases_with_degrees_of_freedom() {
    let mut last = f64::INFINITY;
    for nu in 1..200 {
        let t = stats::t95(nu as f64);
        assert!(t < last && t > 1.959);
        last = t;
    }
}

#[test]
fn bootstrap_is_deterministic_and_centred() {
    let groups: Vec<Vec<f64>> = (0..5)
        .map(|g| (0..30).map(|i| 50.0 + g as f64 + (i % 7) as f64).collect())
        .collect();
    let a = stats::bootstrap(&groups, true, 500, 1);
    let b = stats::bootstrap(&groups, true, 500, 1);
    assert_eq!(
        a.iter().map(|s| s.mean).collect::<Vec<_>>(),
        b.iter().map(|s| s.mean).collect::<Vec<_>>()
    );
    let flat: Vec<f64> = groups.concat();
    let m = stats::mean(&flat);
    let mb = stats::mean(&a.iter().map(|s| s.mean).collect::<Vec<_>>());
    assert!((mb - m).abs() < 0.2, "bootstrap mean {mb} vs {m}");
}

fn scene_paths(tag: &str, s: &Scene, k: usize) -> (std::path::PathBuf, Vec<std::path::PathBuf>) {
    let d = tmpdir(tag);
    let paths = (0..k)
        .map(|i| {
            write(
                &d,
                &format!("i{i}.tif"),
                &Scene {
                    seed: s.seed + i as u64,
                    ..s.clone()
                },
            )
            .0
        })
        .collect();
    (d, paths)
}

/// Every term of the budget is a length: doubling the pixel size must
/// double the mean and every uncertainty, and keep all relative numbers.
#[test]
fn results_scale_with_pixel_size() {
    let (d, paths) = scene_paths(
        "scale",
        &Scene {
            r: 9.0,
            spread: 0.2,
            n: 18,
            touching: 0.3,
            seed: 70,
            ..Scene::default()
        },
        3,
    );
    let run = |px: f64| {
        analyze_paths(
            &paths,
            &Params {
                pixel_size_nm: Some(px),
                bootstrap: 300,
                ..Params::default()
            },
        )
        .unwrap()
        .certificate
    };
    let (a, b) = (run(1.5), run(3.0));
    let f = |c: &serde_json::Value, k: &str| c["result"][k].as_f64().unwrap();
    for k in [
        "mean_ecd_nm",
        "combined_standard_uncertainty_nm",
        "expanded_uncertainty_nm",
    ] {
        assert!(
            (f(&b, k) / f(&a, k) - 2.0).abs() < 1e-9,
            "{k}: {} vs {}",
            f(&a, k),
            f(&b, k)
        );
    }
    assert_eq!(a["result"]["certified"], b["result"]["certified"]);
    let terms = |c: &serde_json::Value| -> Vec<f64> {
        c["uncertainty_budget"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| t["u_nm"].as_f64().unwrap())
            .collect()
    };
    for (x, y) in terms(&a).iter().zip(terms(&b)) {
        assert!((y - 2.0 * x).abs() <= 1e-9 * y.abs().max(1.0), "{x} -> {y}");
    }
    std::fs::remove_dir_all(&d).ok();
}

/// A dark-on-bright image is the photographic negative of a bright-on-dark
/// one: with the polarity set accordingly the particles are the same.
#[test]
fn negative_image_gives_same_particles() {
    let d = tmpdir("negative");
    let s = Scene {
        r: 10.0,
        spread: 0.2,
        n: 16,
        seed: 80,
        ..Scene::default()
    };
    let mut pos = Vec::new();
    let mut neg = Vec::new();
    for i in 0..3 {
        let (px, _) = render(&Scene {
            seed: s.seed + i,
            ..s.clone()
        });
        for (dst, inv) in [(&mut pos, false), (&mut neg, true)] {
            let data: Vec<u8> = px.iter().map(|&v| if inv { 255 - v } else { v }).collect();
            let path = d.join(format!("{}{i}.tif", if inv { "n" } else { "p" }));
            let f = std::fs::File::create(&path).unwrap();
            tiff::encoder::TiffEncoder::new(std::io::BufWriter::new(f))
                .unwrap()
                .write_image::<tiff::encoder::colortype::Gray8>(s.w as u32, s.h as u32, &data)
                .unwrap();
            dst.push(path);
        }
    }
    let p = Params {
        pixel_size_nm: Some(2.0),
        bootstrap: 300,
        ..Params::default()
    };
    let a = analyze_paths(
        &pos,
        &Params {
            polarity: Polarity::Bright,
            ..p.clone()
        },
    )
    .unwrap()
    .certificate;
    let b = analyze_paths(
        &neg,
        &Params {
            polarity: Polarity::Dark,
            ..p
        },
    )
    .unwrap()
    .certificate;
    let (ma, mb) = (
        a["result"]["mean_ecd_nm"].as_f64().unwrap(),
        b["result"]["mean_ecd_nm"].as_f64().unwrap(),
    );
    assert_eq!(a["result"]["n_particles"], b["result"]["n_particles"]);
    assert!((ma - mb).abs() < 1e-3 * ma, "{ma} vs {mb}");
    std::fs::remove_dir_all(&d).ok();
}

/// Input order must not change the measured particles.
#[test]
fn input_order_does_not_change_particles() {
    let (d, mut paths) = scene_paths(
        "order",
        &Scene {
            r: 8.0,
            spread: 0.3,
            n: 20,
            seed: 90,
            ..Scene::default()
        },
        4,
    );
    let p = Params {
        pixel_size_nm: Some(1.0),
        bootstrap: 200,
        selection_test: false,
        ..Params::default()
    };
    let a = analyze_paths(&paths, &p).unwrap().certificate;
    paths.reverse();
    let b = analyze_paths(&paths, &p).unwrap().certificate;
    assert_eq!(a["result"]["n_particles"], b["result"]["n_particles"]);
    let (ma, mb) = (
        a["result"]["mean_ecd_nm"].as_f64().unwrap(),
        b["result"]["mean_ecd_nm"].as_f64().unwrap(),
    );
    assert!((ma - mb).abs() < 1e-9 * ma);
    std::fs::remove_dir_all(&d).ok();
}
