import math

import numpy as np
import pytest
from scipy import ndimage

from particert.manual import measure_areas, measure_lines, report_html, scale_bar, write


def _bar(width=30, size=160, blur=1.0, noise=4.0, seed=1):
    from scipy import ndimage as ndi

    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[:size * 4, :size * 4] / 4.0 - 0.375
    img = (np.abs(yy - size / 2) <= width / 2).astype(float).reshape(size, 4, size, 4).mean(axis=(1, 3))
    return ndi.gaussian_filter(60 + 140 * img, blur) + rng.normal(0, noise, img.shape), rng


def test_sloppy_lines_snap_to_the_edges(tmp_path):
    img, rng = _bar()
    lines = [(x + rng.normal(0, 3), 65 + rng.normal(0, 2.5), x + rng.normal(0, 3), 95 + rng.normal(0, 2.5))
             for x in np.linspace(20, 140, 35)]
    c = measure_lines(img, lines, 2.0)
    r = c["result"]
    assert r["certified"] and r["n"] == 35 and abs(r["mean_nm"] - 60) < 1.0 and r["sd_nm"] < 2.0, r
    assert abs(r["mean_nm"] - 60) <= r["expanded_uncertainty_nm"]
    write(c, str(tmp_path))
    assert (tmp_path / "measurements.csv").read_text().count("\n") == 36


def test_few_lines_are_not_certified_and_lines_without_edge_are_left_out():
    img, _ = _bar()
    c = measure_lines(img, [(80, 65, 80, 95), (10, 10, 40, 10)], 1.0)
    assert not c["result"]["certified"] and c["result"]["n"] == 1
    assert any("left out" in w or "not in the mean" in w for w in c["warnings"])
    with pytest.raises(ValueError):
        measure_lines(img, [(10, 10, 40, 10)], 1.0)
    with pytest.raises(ValueError):
        measure_lines(img, [(80, 65, 80, 95)])


def test_distance_without_snapping():
    c = measure_lines(np.zeros((50, 50)), [(0, 0, 30, 40)], 2.0, snap=False, across=False)
    assert math.isclose(c["result"]["mean_nm"], 100.0)


def test_lines_much_longer_than_a_thin_object():
    img, rng = _bar(width=7, blur=0.3, noise=0.0)
    lines = [(x, 80 - rng.uniform(5, 16), x + rng.normal(0, 2), 80 + rng.uniform(5, 16)) for x in range(20, 141, 4)]
    r = measure_lines(img, lines, 2.0)["result"]
    assert abs(r["mean_nm"] - 14) < 0.7 and r["sd_nm"] < 1.0, r


def test_one_click_areas(tmp_path):
    from PIL import Image

    yy, xx = np.mgrid[:200, :300]
    img = 40 + 160.0 * ((np.hypot(xx - 70, yy - 100) <= 30) | (np.hypot(xx - 200, yy - 100) <= 20))
    img[np.hypot(xx - 70, yy - 100) <= 8] = 40  # a hole is filled
    img += np.random.default_rng(0).normal(0, 4, img.shape)
    c = measure_areas(img, [(85, 100), (205, 100), (90, 105), (10, 10)], 2.0)
    d = [m["value_nm"] for m in c["measurements"]]
    assert c["result"]["n"] == 2 and abs(d[0] - 120) < 3 and abs(d[1] - 80) < 3, d
    assert any("counted once" in w for w in c["warnings"]) and any("(10, 10)" in w for w in c["warnings"])
    assert abs(c["measurements"][0]["area_nm2"] - np.pi * 60**2) < 500
    write(c, str(tmp_path))
    assert "area_nm2" in (tmp_path / "measurements.csv").read_text()
    Image.fromarray(np.clip(img, 0, 255).astype(np.uint8)).save(tmp_path / "a.png")
    assert "<polygon" in report_html(c, str(tmp_path / "a.png"))


def test_click_in_the_middle_of_a_large_object():
    yy, xx = np.mgrid[:360, :520]
    img = 60 + 140.0 * ((np.hypot(xx - 90, yy - 100) <= 50) | (np.hypot(xx - 300, yy - 200) <= 110))
    img += np.random.default_rng(1).normal(0, 6, img.shape)
    d = [m["value_nm"] for m in measure_areas(img, [(90, 100), (300, 200)], 1.0)["measurements"]]
    assert abs(d[0] - 100) < 1.5 and abs(d[1] - 220) < 2, d


def _textured_sphere(r=18, noise=25.0, seed=2):
    """A grainy sphere on a background crossed by bright fibres."""
    from scipy import ndimage as ndi

    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[:200, :200].astype(float)
    img = np.full(xx.shape, 65.0)
    for _ in range(30):
        a, c = rng.uniform(0, np.pi), rng.uniform(-150, 150)
        img[np.abs((xx - 100) * np.sin(a) - (yy - 100) * np.cos(a) - c) <= 0.7] = 120
    img[np.hypot(xx - 100, yy - 100) <= r] = 135
    return ndi.gaussian_filter(img, 0.8) + rng.normal(0, noise, img.shape)


@pytest.mark.parametrize("r", [10, 18, 40])
def test_round_shape_on_a_grainy_textured_background(r):
    c = measure_areas(_textured_sphere(r), [(100 + r // 3, 100 - r // 4)], 1.0, shape="round")
    assert abs(c["result"]["mean_nm"] / (2 * r) - 1) < 0.05, c["result"]["mean_nm"]


def test_round_shape_refuses_plain_noise():
    img = np.random.default_rng(3).normal(80, 25, (200, 200))
    with pytest.raises(ValueError):
        measure_areas(img, [(100, 100)], 1.0)


def test_scale_bar_ends_are_found_from_a_rough_trace():
    img = np.zeros((100, 400))
    img[70:78, 200:300] = 255  # 100 px bar
    for x in (196, 204):
        assert scale_bar(img, x, 75, 297, 72)["length_px"] == 100
    with pytest.raises(ValueError):
        scale_bar(img, 20, 20, 120, 20)


def test_shapes_rods_and_what_is_inside():
    yy, xx = np.mgrid[:400, :600].astype(float)
    th = np.arctan2(yy - 300, xx - 300)
    img = np.full(xx.shape, 40.0)
    img[np.hypot(xx - 80, yy - 80) <= 40] = 180  # sphere
    img[(np.abs(xx - 220) <= 35) & (np.abs(yy - 80) <= 35)] = 180  # cube
    img[(np.abs(xx - 420) <= 80) & (np.abs(yy - 80) <= 16)] = 180  # rod
    img[np.hypot(xx - 300, yy - 300) <= 55 * (1 + 0.55 * np.cos(5 * th))] = 180  # star
    img[np.hypot(xx - 90, yy - 290) <= 60] = 180  # shell ...
    img[np.hypot(xx - 90, yy - 290) <= 28] = 100  # ... and core
    img += np.random.default_rng(4).normal(0, 4, img.shape)
    pts = [(80, 80), (220, 80), (420, 80), (300, 300), (135, 290)]
    m = measure_areas(img, pts, 1.0)["measurements"]
    assert [x["shape"] for x in m] == ["sphere / disc", "cube / square", "rod", "star or branched", "sphere / disc"], [x["shape"] for x in m]
    assert abs(m[2]["width_nm"] - 33) < 2 and abs(m[2]["length_nm"] - 161) < 3
    inner = m[4]["inner"]
    assert abs(inner["diameter_nm"] - 56) < 4 and abs(inner["wall_nm"] - 32) < 3 and inner["tone"] == "darker", inner
    assert all("inner" not in x for x in m[:4])


def test_scale_line_inside_a_black_box():
    img = np.full((100, 500), 130.0)
    img[60:90, 100:430] = 0
    img[74:77, 124:407] = 255
    img[70:80, 220:300] = 0  # label over the middle of the line
    img[72:79, 240:250] = 255
    assert scale_bar(img, 128, 75, 402, 76)["length_px"] == 283


def _squares_side_by_side():
    """Two bright squares of side 60 px joined by a thinner, darker seam."""
    img = np.full((160, 220), 60.0)
    img[50:110, 40:100] = 190.0
    img[50:110, 104:164] = 190.0
    img[52:108, 100:104] = 130.0
    return ndimage.gaussian_filter(img, 1.0) + np.random.default_rng(1).normal(0, 2, img.shape)


def test_touching_objects_are_separated_by_clicking_each():
    c = measure_areas(_squares_side_by_side(), [(70, 80), (134, 80)], 1.0)
    objects = c["measurements"]
    assert len(objects) == 2
    for o in objects:
        assert o["shape"] == "cube / square"
        assert abs(o["width_nm"] - 60) < 4
    assert any("touching objects were separated" in w for w in c["warnings"])


def test_two_clicks_on_one_object_count_it_once():
    c = measure_areas(_squares_side_by_side(), [(55, 65), (80, 95)], 1.0)
    assert len(c["measurements"]) == 1


def test_clicks_on_a_noisy_background_are_refused():
    rng = np.random.default_rng(2)
    img = ndimage.gaussian_filter(rng.normal(40, 25, (300, 300)), 1.0)
    for y, x in ((60, 60), (60, 240), (240, 60), (240, 240)):
        img[y - 20:y + 20, x - 20:x + 20] = 200
    with pytest.raises(ValueError):
        measure_areas(img, [(150, 150), (150, 60)], 1.0)


def test_grain_is_told_from_a_particle_on_a_noisy_image():
    from particert import background, chooser

    rng = np.random.default_rng(4)
    yy, xx = np.mgrid[:400, :400]
    img = ndimage.gaussian_filter(rng.normal(0, 1, (400, 400)), 2.0)
    img = 100 + 20 * img / img.std()  # grain about 5 px wide
    disk = (xx - 100) ** 2 + (yy - 100) ** 2 <= 25**2
    small = (xx - 300) ** 2 + (yy - 100) ** 2 <= 5**2
    img[disk] += 60  # 3 times the grain and wide: a faint particle
    img[small] += 150  # few grains wide, but plainly brighter
    grain = background.grain_size(img)
    assert 3 < grain < 8
    assert background.noisy(background.image_stats(img, chooser.gradient(img)))
    assert not background.is_grain(img, disk, (0, 0), grain)
    assert not background.is_grain(img, small, (0, 0), grain)
    speck, n = ndimage.label(ndimage.gaussian_filter(img, 1.0)[250:] > 120)
    size = np.bincount(speck.ravel())[1:]
    for k in np.argsort(size)[-5:] + 1:  # the largest specks of grain
        assert background.is_grain(img, speck == k, (0, 250), grain)


def test_light_patches_are_background_when_the_particles_are_dark():
    from particert import background

    rng = np.random.default_rng(6)
    yy, xx = np.mgrid[:800, :800]
    img = ndimage.gaussian_filter(rng.normal(0, 1, (800, 800)), 2.0)
    img = 100 + 20 * img / img.std()
    assert 0.9 < background.tone(img) < 1.1  # noise alone has no tone
    dark = np.zeros((800, 800), dtype=bool)
    for x, y in ((150, 150), (400, 200), (650, 150), (200, 600), (500, 620)):
        dark |= (xx - x) ** 2 + (yy - y) ** 2 <= 25**2
    patch = (xx - 650) ** 2 + (yy - 450) ** 2 <= 20**2
    img[dark] -= 50
    img[patch] += 30
    found = background.tone(img)
    assert found < background.ONE_TONE
    one = (xx - 400) ** 2 + (yy - 200) ** 2 <= 25**2
    assert background.is_other_tone(img, patch, (0, 0), found)
    assert not background.is_other_tone(img, one, (0, 0), found)
    support = (xx - 400) ** 2 + (yy - 400) ** 2 <= 380**2
    assert background.is_other_tone(img, support, (0, 0), found)  # it holds the particles
    img[patch] += 120  # plainly lighter: not a patch of support
    assert not background.is_other_tone(img, patch, (0, 0), found)


def test_object_next_to_a_black_data_bar():
    img = np.full((240, 320), 95.0)
    img[60:140, 100:180] = 180.0
    img[200:] = 0.0
    img = ndimage.gaussian_filter(img, 1.0) + np.random.default_rng(3).normal(0, 2, img.shape)
    c = measure_areas(img, [(140, 100)], 1.0)
    assert abs(c["measurements"][0]["width_nm"] - 80) < 4


def test_one_cut_object_does_not_lose_its_group():
    img = _squares_side_by_side()[:, :150]  # the right-hand square is now cut off
    c = measure_areas(img, [(70, 80), (134, 80)], 1.0)
    assert len(c["measurements"]) == 1
    assert abs(c["measurements"][0]["width_nm"] - 60) < 5
    assert any("image border" in w for w in c["warnings"])


def test_outer_edge_includes_the_faint_ramp():
    img = np.full((160, 160), 60.0)
    img[50:110, 50:110] = 190.0
    img = ndimage.gaussian_filter(img, 3.0) + np.random.default_rng(4).normal(0, 1, img.shape)
    half = measure_areas(img, [(80, 80)], 1.0)["measurements"][0]
    outer = measure_areas(img, [(80, 80)], 1.0, edge_level=0.2)["measurements"][0]
    assert abs(half["width_nm"] - 60) < 3
    assert outer["width_nm"] > half["width_nm"] + 2


def test_two_clicks_separate_overlapping_discs_but_not_one_object():
    y, x = np.mgrid[0:200, 0:200]
    disc = lambda cx: (x - cx) ** 2 + (y - 100) ** 2 <= 400
    img = ndimage.gaussian_filter(np.where(disc(84) | disc(116), 180.0, 70.0), 1)  # 8 px overlap
    r = measure_areas(img, [[84, 100], [116, 100]], 1.0)
    assert [round(m["value_nm"]) for m in r["measurements"]] == pytest.approx([40, 40], abs=2)
    rod = ndimage.gaussian_filter(np.where((abs(x - 100) <= 60) & (abs(y - 100) <= 12), 180.0, 70.0), 1)
    assert len(measure_areas(rod, [[60, 100], [140, 100]], 1.0)["measurements"]) == 1
    one = ndimage.gaussian_filter(np.where(disc(100), 180.0, 70.0), 1)
    assert len(measure_areas(one, [[88, 100], [112, 100]], 1.0)["measurements"]) == 1


def test_unclicked_touching_neighbours_do_not_inflate_the_uncertainty():
    img = np.full((200, 400), 70.0)
    for x0 in (40, 122, 204, 286):  # four squares in a row, 2 px seams
        img[60:140, x0:x0 + 80] = 180.0
    img = ndimage.gaussian_filter(img, 1)
    r = measure_areas(img, [[80, 100], [162, 100]], 1.0)
    for m in r["measurements"]:
        assert m["value_nm"] == pytest.approx(90.3, abs=4)
    u = {t["source"]: t["u_nm"] for t in r["uncertainty_budget"]}
    assert u["edge_definition"] < 4, u
    assert u["outline"] == pytest.approx(0.07 * r["result"]["mean_nm"])


def test_line_across_a_particle_with_dark_inside_gives_the_outer_width():
    y, x = np.mgrid[0:200, 0:200]
    r = np.hypot(x - 100, y - 100)
    img = np.full((200, 200), 40.0)
    img[r <= 40] = 100.0  # dim interior
    img[(r <= 40) & (r > 32)] = 220.0  # bright rim
    img = ndimage.gaussian_filter(img, 1)
    m = measure_lines(img, [[58, 100, 142, 100]], 1.0)["measurements"][0]
    assert m["used"] and m["value_nm"] == pytest.approx(80, abs=4), m


def test_a_cluster_taken_as_one_object_is_flagged():
    y, x = np.mgrid[0:200, 0:200]
    cluster = np.zeros((200, 200), bool)
    for cx, cy in ((70, 100), (100, 100), (130, 100), (100, 70), (100, 130)):  # a cross of merged discs
        cluster |= (x - cx) ** 2 + (y - cy) ** 2 <= 18 ** 2
    img = ndimage.gaussian_filter(np.where(cluster, 180.0, 70.0), 1)
    assert measure_areas(img, [[100, 100]], 1.0)["measurements"][0]["check"]
    one = ndimage.gaussian_filter(np.where((x - 100) ** 2 + (y - 100) ** 2 <= 40 ** 2, 180.0, 70.0), 1)
    assert not measure_areas(one, [[100, 100]], 1.0)["measurements"][0]["check"]


def test_a_line_across_a_shaded_sphere_reaches_both_edges():
    from scipy import ndimage as ndi

    yy, xx = np.mgrid[:200, :200].astype(float)
    r = np.hypot(xx - 100, yy - 100)
    ball = (r <= 60) * (60 + 170 * np.clip(1 - (np.hypot(xx - 75, yy - 75) / 110) ** 2, 0, 1))
    img = ndi.gaussian_filter(np.where(r <= 60, ball, 20.0), 1.0)
    c = measure_lines(img, [(45, 45, 153, 153)], 1.0)
    assert abs(c["result"]["mean_nm"] - 120) < 6, c["measurements"]


def test_background_filter_keeps_a_clear_object():
    from particert import background, chooser

    img = np.full((200, 200), 60.0)
    yy, xx = np.mgrid[:200, :200]
    mask = (xx - 100) ** 2 + (yy - 100) ** 2 <= 30**2
    img[mask] = 190.0
    img = ndimage.gaussian_filter(img, 1.0) + np.random.default_rng(5).normal(0, 3, img.shape)
    gm = chooser.gradient(img)
    row = background.features(img, img, gm, background.image_stats(img, gm), 100, 100, mask, (0, 0))
    assert len(row) == len(background.NAMES) and not background.is_background(row)


def test_soft_edges_are_named_on_the_certificate():
    yy, xx = np.mgrid[:200, :200]
    r = np.hypot(xx - 100.0, yy - 100.0)
    dome = 20 + 200 * np.clip(1 - r / 50.0, 0, None)  # a cone: no flat top, no wall
    disc = ndimage.gaussian_filter(np.where(r <= 50, 220.0, 20.0), 1.0)
    line = [(45, 100, 155, 100)]
    soft = measure_lines(dome, line, 1.0)
    assert any("soft edges" in w for w in soft["warnings"])
    assert not any("soft edges" in w for w in measure_lines(disc, line, 1.0)["warnings"])
    outer = measure_lines(dome, line, 1.0, edge_level=0.2)
    assert outer["result"]["mean_nm"] > soft["result"]["mean_nm"]
    assert not any("soft edges" in w for w in outer["warnings"])


def test_many_close_points_widen_the_uncertainty_of_a_length():
    from particert.points import measure_points

    rng = np.random.default_rng(0)
    t = np.linspace(0, 2 * np.pi, 60, endpoint=False)
    true = np.column_stack([20 * np.cos(t), 20 * np.sin(t)]) + 50
    for _ in range(20):
        v = measure_points("polygon", (true + rng.normal(0, 1, true.shape)).tolist(), 1.0, pixel_size_u=0.0)
        p = {x["name"]: x for x in v["values"]}["perimeter"]
        assert abs(p["value"] - 2 * 60 * 20 * np.sin(np.pi / 60)) <= p["expanded_uncertainty"]
        assert p["noise_lengthening"] > 10


@pytest.mark.parametrize("width", [8, 16])
def test_the_width_of_a_clicked_rod(width):
    yy, xx = np.mgrid[:200, :200]
    c, s = math.cos(0.5), math.sin(0.5)
    u, v = c * (xx - 100.0) + s * (yy - 100.0), -s * (xx - 100.0) + c * (yy - 100.0)
    rod = np.hypot(np.clip(np.abs(u) - (80 - width) / 2, 0, None), v) <= width / 2
    a = ndimage.gaussian_filter(np.where(rod, 190.0, 50.0), 1.0) + np.random.default_rng(1).normal(0, 5, rod.shape)
    m = measure_areas(a, [(100, 100)], 1.0)["measurements"][0]
    assert m["width_nm"] == pytest.approx(width, rel=0.07)
    assert m["length_nm"] == pytest.approx(80, rel=0.05)
    (s,) = measure_areas(a, [(100, 100)], 1.0)["shapes"].values()
    assert 0 < s["U_width_nm"] < 0.4 * width and abs(s["mean_width_nm"] - width) <= s["U_width_nm"]
    assert abs(s["mean_length_nm"] - 80) <= s["U_length_nm"]


def _drawn(inside, noise=5.0, n=200, levels=(60.0, 200.0)):
    """Image of a region (function of x, y centred at 100, 100), blurred."""
    from scipy.ndimage import gaussian_filter

    yy, xx = (np.mgrid[0:4 * n, 0:4 * n] + 0.5) / 4 - 100
    cov = np.asarray(inside(xx, yy), float).reshape(n, 4, n, 4).mean(axis=(1, 3))
    a = gaussian_filter(levels[0] + (levels[1] - levels[0]) * cov, 1.0)
    return np.clip(a + np.random.default_rng(0).normal(0, noise, a.shape), 0, 255).astype(np.uint8)


@pytest.mark.parametrize("noise", [5, 30])
@pytest.mark.parametrize("name, inside", [
    ("sphere / disc", lambda x, y: np.hypot(x, y) < 25),
    ("cube / square", lambda x, y: np.maximum(abs(.9 * x + .436 * y), abs(.9 * y - .436 * x)) < 22),
    ("triangle", lambda x, y: (y > -17) & (abs(x) * 1.732 + y < 34)),
    ("hexagon or faceted", lambda x, y: np.maximum(abs(x), abs(x) / 2 + abs(y) * .866) < 26),
    ("ellipse / oval", lambda x, y: (x / 32) ** 2 + (y / 22) ** 2 < 1),
])
def test_shape_is_named_right_also_with_noise(name, inside, noise):
    m = measure_areas(_drawn(inside, noise), [[100, 100]], 1.0)["measurements"][0]
    assert m["shape"] == name


def test_long_oval_is_not_a_rod_and_keeps_its_width():
    m = measure_areas(_drawn(lambda x, y: (x / 50) ** 2 + (y / 20) ** 2 < 1), [[100, 100]], 1.0)["measurements"][0]
    assert m["shape"] == "ellipse / oval"
    assert m["width_nm"] == pytest.approx(40, rel=0.04)


def test_faint_shell_around_the_core_is_pointed_out():
    def shell(x, y):
        r = np.hypot(x, y)
        return np.where(r < 16, 1.0, np.where(r < 28, 0.35, 0.0))

    c = measure_areas(_drawn(shell), [[100, 100]], 1.0)
    assert c["measurements"][0]["check"] and any("fainter layer" in w for w in c["warnings"])
    assert measure_areas(_drawn(shell), [[100, 100]], 1.0, edge_level=0.2)["measurements"][0]["check"]
    plain = measure_areas(_drawn(lambda x, y: np.hypot(x, y) < 16), [[100, 100]], 1.0)
    assert not plain["measurements"][0]["check"]


def _rod_mask(shape, cx, cy, length, width, angle):
    yy, xx = np.mgrid[:shape[0], :shape[1]]
    c, s = np.cos(angle), np.sin(angle)
    u, v = (xx - cx) * c + (yy - cy) * s, -(xx - cx) * s + (yy - cy) * c
    return np.hypot(np.maximum(np.abs(u) - (length - width) / 2, 0), v) <= width / 2


def _banded_rods():
    """Large dark rods, side by side, each with zones of different grey level."""
    rng = np.random.default_rng(5)
    img = np.full((900, 900), 200.0)
    xx = np.mgrid[:900, :900][1]
    # Diffraction contrast: the grey level changes gradually along the rod.
    inside = 60 + 50 * np.exp(-((xx - 330) / 60) ** 2) - 30 / (1 + np.exp(-(xx - 560) / 12))
    for cy in (250, 450, 650):
        rod = _rod_mask(img.shape, 450, cy, 600, 150, 0.1)
        img[rod] = inside[rod]
    img = np.clip(ndimage.gaussian_filter(img, 1.5) + rng.normal(0, 8, img.shape), 0, 255)
    return img


@pytest.mark.parametrize("x", [330, 450, 640])
def test_a_large_rod_with_uneven_inside_is_outlined_whole(x):
    m = measure_areas(_banded_rods(), [[x, 450]], 1.0)["measurements"][0]
    assert m["length_nm"] == pytest.approx(600, rel=0.03)
    assert m["width_nm"] == pytest.approx(150, rel=0.03)


def test_two_dark_zones_of_one_rod_count_once():
    img = np.full((900, 900), 200.0)
    xx = np.mgrid[:900, :900][1]
    rod = _rod_mask(img.shape, 450, 450, 600, 150, 0.0)
    img[rod] = (75 - 50 / (1 + np.exp(-(np.abs(xx - 450) - 130) / 12)))[rod]
    img = ndimage.gaussian_filter(img, 1.5) + np.random.default_rng(3).normal(0, 6, img.shape)
    cert = measure_areas(img, [[250, 450], [650, 450]], 1.0)
    assert len(cert["measurements"]) == 1
    assert cert["measurements"][0]["length_nm"] == pytest.approx(600, rel=0.03)
    assert any("counted once" in w for w in cert["warnings"])


def test_small_crystals_in_a_dense_array_on_an_uneven_background():
    rng = np.random.default_rng(4)
    yy, xx = np.mgrid[:400, :400]
    img = 60 + 80 * xx / 400
    centres = [(x, y) for y in range(40, 380, 40) for x in range(40, 380, 40)]
    for x, y in centres:
        img[np.hypot(xx - x, yy - y) <= 14] += 45
    img = np.clip(ndimage.gaussian_filter(img, 2) + rng.normal(0, 14, img.shape), 0, 255)
    cert = measure_areas(img, [list(c) for c in centres[::4]], 1.0)
    values = [m["value_nm"] for m in cert["measurements"]]
    assert len(values) >= 0.85 * len(centres[::4])
    assert np.median(values) == pytest.approx(28, rel=0.05)


def test_the_second_attempt_stays_inside_the_image():
    from particert.chooser import first

    img = np.full((300, 300), 200.0)
    img[_rod_mask(img.shape, 60, 60, 110, 50, 0.0)] = 60
    got = first(ndimage.gaussian_filter(img, 1.5), 60, 60)
    assert got is not None
    part, off = got[0], got[3]
    assert min(off) >= 0 and off[1] + part.shape[0] <= 300 and off[0] + part.shape[1] <= 300


def test_the_second_attempt_finds_nothing_in_noise():
    rng = np.random.default_rng(6)
    img = np.clip(rng.normal(120, 20, (400, 400)), 0, 255)
    for p in rng.integers(60, 340, (12, 2)):
        with pytest.raises(ValueError):
            measure_areas(img, [[int(p[0]), int(p[1])]], 1.0)


def _touching(centres, r=30, size=220):
    y, x = np.indices((size, size))
    mask = np.zeros((size, size), bool)
    for cx, cy in centres:
        mask |= (x - cx) ** 2 + (y - cy) ** 2 <= r * r
    return mask


def _painted(mask):
    return np.where(mask, 180.0, 60.0) + np.random.default_rng(0).normal(0, 3, mask.shape)


def test_group_that_cannot_be_divided_is_marked(monkeypatch):
    """Four disks in a square fill their convex hull as well as one rough particle."""
    from particert import cluster
    from particert.manual import CONCAVE, _solidity

    monkeypatch.setattr(cluster, "isolate", lambda *a: None)
    group = _touching([(80, 80), (136, 80), (80, 136), (136, 136)])
    cert = measure_areas(_painted(group), [[80, 80]], 1.0)
    m = cert["measurements"][0]
    assert m["value_nm"] > 90  # the whole group was outlined ...
    assert _solidity(ndimage.binary_fill_holes(group)) >= CONCAVE
    assert m["check"] and any("deep notches" in w for w in cert["warnings"])  # ... and it says so


@pytest.mark.parametrize("scale", [1, 3])
@pytest.mark.parametrize("centres", [[(80, 80), (138, 80)], [(80, 80), (139, 80), (109, 131)],
                                     [(80, 80), (139, 80), (80, 139), (139, 139)]])
def test_one_click_takes_one_particle_of_a_group(centres, scale):
    group = np.kron(_touching(centres), np.ones((scale, scale), bool))
    for cx, cy in centres[:2]:
        cert = measure_areas(_painted(group), [[cx * scale, cy * scale]], 1.0)
        m = cert["measurements"][0]
        assert m["value_nm"] == pytest.approx(60 * scale, rel=0.06)
        assert m["check"] and any("cut from a group" in w for w in cert["warnings"])


def test_ragged_thin_rod_is_not_cut():
    """Noise makes the outline of a thin rod ragged; it is still one particle."""
    y, x = np.indices((160, 260))
    rod = (abs(x - 130) <= 40) & (abs(y - 80) <= 4)
    ragged = rod & ~((y > 82) & (x % 23 < 5)) & ~((y < 78) & (x % 31 < 5))
    cert = measure_areas(_painted(ragged), [[130, 80]], 1.0)
    assert cert["measurements"][0]["length_nm"] > 75
    assert not any("cut from a group" in w for w in cert["warnings"])


def test_second_notch_of_single_shapes():
    from particert.manual import TWO_NOTCHES, _second_notch

    y, x = np.indices((220, 220))
    ellipse = ((x - 110) / 80) ** 2 + ((y - 110) / 35) ** 2 <= 1
    square = (abs(x - 110) < 45) & (abs(y - 110) < 45)
    triangle = (y > 60) & (y < 160) & (abs(x - 110) < (y - 60) * 0.58)
    bean = ellipse & ((x - 110) ** 2 + (y - 60) ** 2 > 35 ** 2)  # one deep notch only
    for shape in (ellipse, square, triangle, bean):
        assert _second_notch(shape) <= TWO_NOTCHES
        assert _second_notch(np.kron(shape, np.ones((3, 3), bool))) <= TWO_NOTCHES
    for d in range(4, 14):  # small round particles
        assert _second_notch(_touching([(20, 20)], r=d / 2, size=40)) <= TWO_NOTCHES
    assert _second_notch(_touching([(80, 110), (138, 110)])) > TWO_NOTCHES


def test_one_click_takes_a_particle_much_smaller_than_its_group():
    """Thirty touching disks: each is a small part of the group."""
    centres = [(40 + 43 * i + (21 if j % 2 else 0), 40 + 38 * j) for j in range(5) for i in range(6)]
    group = _touching(centres, r=22, size=330)
    cert = measure_areas(_painted(group), [[centres[14][0], centres[14][1]]], 1.0)
    m = cert["measurements"][0]
    assert m["value_nm"] == pytest.approx(44, rel=0.08)
    assert m["check"] and any("cut from a group" in w for w in cert["warnings"])


def test_a_blurred_edge_is_marked_and_a_sharp_one_is_not():
    from scipy import ndimage as ndi

    yy, xx = np.mgrid[:200, :200]
    disk = 40 + 140.0 * (np.hypot(xx - 100, yy - 100) <= 14)
    noise = np.random.default_rng(3).normal(0, 2, disk.shape)
    sharp = measure_areas(ndi.gaussian_filter(disk, 0.8) + noise, [(100, 100)], 1.0)
    blurred = measure_areas(ndi.gaussian_filter(disk, 5) + noise, [(100, 100)], 1.0)
    assert not sharp["measurements"][0]["check"] and not any("blurred edge" in w for w in sharp["warnings"])
    assert blurred["measurements"][0]["check"] and any("blurred edge" in w for w in blurred["warnings"])


def _with_strip():
    """Disks above, beside and cut by a white strip with text, and one below it."""
    yy, xx = np.mgrid[:400, :500]
    img = np.full(xx.shape, 50.0)
    for x, y, r in ((100, 100, 20), (200, 300, 25), (300, 270, 20), (400, 370, 14)):
        img[np.hypot(xx - x, yy - y) <= r] = 170
    img += np.random.default_rng(5).normal(0, 3, img.shape)
    img[305:345] = 255  # the strip
    img[315:335, 40:440:8] = 0
    img[315:335, 41:441:8] = 0
    return img


def test_an_information_strip_inside_the_image_is_a_border():
    cert = measure_areas(_with_strip(), [(100, 100), (200, 290), (300, 270), (400, 370), (250, 325)], 1.0)
    assert [m["point"] for m in cert["measurements"]] == [[100, 100], [300, 270], [400, 370]]
    assert [m["value_nm"] for m in cert["measurements"]] == pytest.approx([40, 40, 28], rel=0.05)
    assert [q["point"] for q in cert["left_out"]] == [[200, 290], [250, 325]] or \
        [q["point"] for q in cert["left_out"]] == [[250, 325], [200, 290]]
    assert any("information strip" in w for w in cert["warnings"])


def test_lines_ending_on_the_information_strip_are_left_out():
    whole, cut = (78, 100, 122, 100), (200, 273, 200, 307)
    cert = measure_lines(_with_strip(), [whole, cut], 1.0)
    assert [m["used"] for m in cert["measurements"]] == [True, False]
    assert any("end on the information strip" in w for w in cert["warnings"])
    assert measure_lines(_with_strip(), [cut], 1.0, snap=False)["result"]["n"] == 1  # the user's own ends


def test_the_other_area_tools_take_the_strip_as_a_border():
    from particert.cellpose_click import measure_areas_cellpose
    from particert.grains import measure_grains
    from particert.threshold import measure_threshold

    img = _with_strip()
    yy, xx = np.mgrid[:400, :500]
    lab = np.zeros(img.shape, dtype=np.int32)
    for k, (x, y, r) in enumerate(((100, 100, 20), (200, 300, 25), (300, 270, 20), (400, 370, 14)), 1):
        lab[(np.hypot(xx - x, yy - y) <= r) & ((yy < 303) | (yy > 346))] = k
    points = [(100, 100), (200, 290), (300, 270), (250, 325)]
    cert = measure_areas_cellpose(img, points, 1.0, label_image=lab)
    assert [m["point"] for m in cert["measurements"]] == [[100, 100], [300, 270]]
    assert ["strip" in q["reason"] for q in cert["left_out"]] == [True, True]
    # Whole disks only, and no letters of the strip.
    cert = measure_threshold(img, 1.0)
    assert sorted(m["value_nm"] for m in cert["measurements"]) == pytest.approx([28, 40, 40], rel=0.05)
    assert 50 < cert["threshold"]["level"] < 170
    cert = measure_grains(img, points, 1.0, second=False)
    assert [q["point"] for q in cert["left_out"] if "strip" in q["reason"]] == [[200, 290], [250, 325]]


def test_a_bright_band_without_text_is_not_a_strip():
    from particert.manual import _strip

    img = _with_strip()
    assert _strip(img) == (304, 346)
    img[305:345] = 255
    assert _strip(img) is None
    img[:, 60::80] = 255  # a grid of fibres, the horizontal one slightly tilted
    img[303:305, :200] = 255
    assert _strip(img) is None


def _with_marks():
    """Two disks, a horizontal rod, a scale bar with three letters, and a label box."""
    from scipy import ndimage as ndi

    yy, xx = np.mgrid[:300, :400]
    img = np.full(xx.shape, 70.0)
    img[np.hypot(xx - 100, yy - 100) <= 20] = 170
    img[np.hypot(xx - 220, yy - 90) <= 25] = 170
    img[(np.abs(yy - 180) <= 6) & (np.abs(xx - 120) <= 40)] = 170
    img = ndi.gaussian_filter(img, 1.0) + np.random.default_rng(6).normal(0, 3, img.shape)
    img[270:276, 290:370] = 255  # the bar
    for x in (300, 320, 340):  # E F E
        img[245:263, x:x + 3] = 255
        for y in (245, 252, 260) if x != 320 else (245, 252):
            img[y:y + 3, x:x + 11] = 255
    img[10:40, 10:40] = 255  # the box, with an H
    img[16:34, 18:21] = img[16:34, 29:32] = img[24:27, 18:32] = 0
    return img


def test_bars_letters_and_labels_are_not_particles():
    from particert.drawn import DRAWN, kind

    img = _with_marks()
    marks = [(330, 272), (301, 255), (321, 250), (345, 246), (19, 30), (12, 12)]
    assert [kind(img, *p) for p in marks] == ["bar", "text", "text", "text", "text", "box"]
    disks = [(100, 100), (220, 90), (120, 180)]
    assert [kind(img, *p) for p in disks] == [None] * 3
    cert = measure_areas(img, disks + marks, 1.0)
    assert [m["point"] for m in cert["measurements"]] == [list(p) for p in disks]
    assert [(q["point"], q["reason"]) for q in cert["left_out"]] == [(list(p), DRAWN) for p in marks]


def test_a_black_and_white_image_has_no_marks():
    from particert.drawn import kind

    assert kind(np.where(_with_marks() > 120, 255.0, 0.0), 120, 180) is None


def test_cellpose_clicks_leave_out_the_marks():
    from scipy import ndimage as ndi

    from particert.cellpose_click import measure_areas_cellpose
    from particert.drawn import DRAWN

    img = _with_marks()
    lab = ndi.label(ndi.gaussian_filter(img, 1) > 120)[0]
    cert = measure_areas_cellpose(img, [(100, 100), (330, 272), (301, 255)], 1.0, label_image=lab)
    assert [m["point"] for m in cert["measurements"]] == [[100, 100]]
    assert [q["reason"] for q in cert["left_out"]] == [DRAWN, DRAWN]


def test_the_threshold_does_not_count_letters_or_bars():
    from particert.threshold import measure_threshold

    cert = measure_threshold(_with_marks(), 1.0, bright=True, min_area_px=30)
    assert cert["result"]["n"] == 3  # two disks and the rod
    assert sum("drawn on the image were left out" in w for w in cert["warnings"]) == 1
