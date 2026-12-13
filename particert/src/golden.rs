//! Golden tests: fixed synthetic scenes must give the stored certificate
//! numbers. Any change to a result (deliberate or not) fails here.
//!
//! Regenerate after a deliberate change with
//! `PARTICERT_UPDATE_GOLDEN=1 cargo test golden` and review the diff of
//! `tests/golden/expected.json`.

use crate::analysis::{analyze_paths, Params, Polarity};
use crate::testutil::{tmpdir, write, Scene};
use serde_json::{json, Map, Value};
use std::path::PathBuf;

const REL_TOL: f64 = 1e-6;

fn scenarios() -> Vec<(&'static str, Vec<Scene>, Params)> {
    let base = Params {
        pixel_size_nm: Some(2.0),
        bootstrap: 400,
        ..Params::default()
    };
    let imgs = |s: Scene, k: usize| -> Vec<Scene> {
        (0..k)
            .map(|i| Scene {
                seed: s.seed + 100 * i as u64,
                ..s.clone()
            })
            .collect()
    };
    vec![
        (
            "isolated_sem_3img",
            imgs(
                Scene {
                    r: 10.0,
                    spread: 0.2,
                    n: 20,
                    seed: 11,
                    ..Scene::default()
                },
                3,
            ),
            base.clone(),
        ),
        (
            "isolated_tem_dark_3img",
            imgs(
                Scene {
                    r: 12.0,
                    spread: 0.15,
                    n: 16,
                    bright: false,
                    seed: 21,
                    ..Scene::default()
                },
                3,
            ),
            Params {
                polarity: Polarity::Dark,
                ..base.clone()
            },
        ),
        (
            "touching_pairs_4img",
            imgs(
                Scene {
                    r: 9.0,
                    spread: 0.1,
                    n: 24,
                    touching: 0.5,
                    seed: 31,
                    ..Scene::default()
                },
                4,
            ),
            base.clone(),
        ),
        (
            "single_image",
            imgs(
                Scene {
                    r: 8.0,
                    spread: 0.3,
                    n: 30,
                    seed: 41,
                    ..Scene::default()
                },
                1,
            ),
            base.clone(),
        ),
        (
            "tiny_incomplete",
            imgs(
                Scene {
                    r: 2.6,
                    n: 40,
                    seed: 51,
                    ..Scene::default()
                },
                1,
            ),
            base.clone(),
        ),
        (
            "no_selection_test",
            imgs(
                Scene {
                    r: 10.0,
                    n: 20,
                    seed: 61,
                    ..Scene::default()
                },
                3,
            ),
            Params {
                selection_test: false,
                ..base.clone()
            },
        ),
    ]
}

/// The numbers that are pinned.
fn extract(c: &Value) -> Value {
    let r = &c["result"];
    let mut terms = Map::new();
    for t in c["uncertainty_budget"].as_array().unwrap() {
        terms.insert(t["source"].as_str().unwrap().to_string(), t["u_nm"].clone());
    }
    let sel = &c["selection_test"];
    json!({
        "mean_ecd_nm": r["mean_ecd_nm"],
        "combined_standard_uncertainty_nm": r["combined_standard_uncertainty_nm"],
        "expanded_uncertainty_nm": r["expanded_uncertainty_nm"],
        "coverage_factor": r["coverage_factor"],
        "n_particles": r["n_particles"],
        "certified": r["certified"],
        "budget_complete": r["budget_complete"],
        "budget": terms,
        "dominant_source": c["dominant_source"],
        "mc_interval_covered": c["monte_carlo_check"]["gum_interval_covers"],
        "mc_interval_95_nm": c["monte_carlo_check"]["interval_95_nm"],
        "size_selective": if sel.is_null() { Value::Null } else { sel["size_selective"].clone() },
        "capture_ratio": if sel.is_null() { Value::Null } else { sel["capture_ratio_d90_d10"].clone() },
    })
}

fn close(a: &Value, b: &Value, path: &str, errs: &mut Vec<String>) {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => {
            let (x, y) = (x.as_f64().unwrap(), y.as_f64().unwrap());
            if (x - y).abs() > REL_TOL * x.abs().max(y.abs()) + 1e-12 {
                errs.push(format!("{path}: got {x}, expected {y}"));
            }
        }
        (Value::Object(x), Value::Object(y)) => {
            let keys: std::collections::BTreeSet<&String> = x.keys().chain(y.keys()).collect();
            for k in keys {
                close(
                    x.get(k).unwrap_or(&Value::Null),
                    y.get(k).unwrap_or(&Value::Null),
                    &format!("{path}.{k}"),
                    errs,
                );
            }
        }
        (Value::Array(x), Value::Array(y)) if x.len() == y.len() => {
            for (i, (u, v)) in x.iter().zip(y).enumerate() {
                close(u, v, &format!("{path}[{i}]"), errs);
            }
        }
        _ if a == b => {}
        _ => errs.push(format!("{path}: got {a}, expected {b}")),
    }
}

#[test]
fn golden_certificates() {
    let file = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/golden/expected.json");
    let mut got = Map::new();
    for (name, scenes, p) in scenarios() {
        let d = tmpdir(&format!("golden_{name}"));
        let mut radii = Vec::new();
        let paths: Vec<PathBuf> = scenes
            .iter()
            .enumerate()
            .map(|(i, s)| {
                let (path, r) = write(&d, &format!("img{i}.tif"), s);
                radii.extend(r);
                path
            })
            .collect();
        let truth = 2.0 * radii.iter().sum::<f64>() / radii.len() as f64 * p.pixel_size_nm.unwrap();
        let v = match analyze_paths(&paths, &p) {
            Ok(a) => {
                let mut v = extract(&a.certificate);
                // A certified result must cover the true mean diameter.
                if v["certified"] == json!(true) {
                    let (m, u) = (
                        v["mean_ecd_nm"].as_f64().unwrap(),
                        v["expanded_uncertainty_nm"].as_f64().unwrap(),
                    );
                    assert!(
                        (m - truth).abs() <= u,
                        "{name}: {m} ± {u} misses true mean {truth}"
                    );
                }
                v["true_mean_ecd_nm"] = json!(truth);
                v
            }
            Err(e) => json!({ "error": e.replace(&d.display().to_string(), "<dir>") }),
        };
        got.insert(name.to_string(), v);
        std::fs::remove_dir_all(&d).ok();
    }
    let got = Value::Object(got);
    if std::env::var("PARTICERT_UPDATE_GOLDEN").is_ok() {
        std::fs::create_dir_all(file.parent().unwrap()).unwrap();
        std::fs::write(&file, serde_json::to_string_pretty(&got).unwrap() + "\n").unwrap();
        return;
    }
    let want: Value = serde_json::from_str(
        &std::fs::read_to_string(&file)
            .expect("tests/golden/expected.json missing; run with PARTICERT_UPDATE_GOLDEN=1"),
    )
    .unwrap();
    let mut errs = Vec::new();
    close(&got, &want, "", &mut errs);
    assert!(errs.is_empty(), "golden mismatch:\n{}", errs.join("\n"));
}

#[test]
#[ignore]
fn polarity_bias_probe() {
    for bright in [true, false] {
        for r in [6.0, 12.0, 20.0] {
            let d = tmpdir(&format!("probe_{bright}_{r}"));
            let mut paths = Vec::new();
            let mut truth = Vec::new();
            for i in 0..3 {
                let (p, radii) = write(
                    &d,
                    &format!("i{i}.tif"),
                    &Scene {
                        r,
                        spread: 0.0,
                        n: 12,
                        bright,
                        seed: 5 + i,
                        ..Scene::default()
                    },
                );
                paths.push(p);
                truth.extend(radii);
            }
            let p = Params {
                pixel_size_nm: Some(1.0),
                bootstrap: 200,
                selection_test: false,
                polarity: if bright {
                    Polarity::Bright
                } else {
                    Polarity::Dark
                },
                ..Params::default()
            };
            let a = analyze_paths(&paths, &p).unwrap();
            let m = a.certificate["result"]["mean_ecd_nm"].as_f64().unwrap();
            let t = 2.0 * truth.iter().sum::<f64>() / truth.len() as f64;
            let sw = &a.certificate["edge_sweep"];
            println!("bright={bright} r={r}: mean {m:.3} truth {t:.3} err {:+.2} %  bg {} fg {}  sweep raw {:?}", 100.0 * (m / t - 1.0),
                a.certificate["inputs"][0]["background_level"], a.certificate["inputs"][0]["particle_level"],
                sw.as_array().unwrap().iter().map(|s| (s["mean_ecd_raw_nm"].as_f64().unwrap() * 100.0).round() / 100.0).collect::<Vec<_>>());
            std::fs::remove_dir_all(&d).ok();
        }
    }
}
