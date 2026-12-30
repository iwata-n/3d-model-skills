"""python -m unittest discover -s tests  （合成画像のみ。実機やスライサーは不要）"""
import csv, json, subprocess, sys, tempfile, unittest, zipfile
from pathlib import Path

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import litho  # noqa: E402

CLI = [sys.executable, str(ROOT / "scripts/litho.py")]


def run(*a, ok=True):
    r = subprocess.run(CLI + [str(x) for x in a], capture_output=True, text=True, encoding="utf-8")
    if ok and r.returncode:
        raise AssertionError(r.stdout + r.stderr)
    return r


class LithoTest(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory(); self.d = Path(self.t.name)
        # 左上だけ赤い非対称画像。向きの取り違えを検出する
        a = np.full((60, 100, 3), 255, np.uint8); a[:30, :40] = (220, 20, 30); a[40:, 60:] = (10, 10, 12)
        Image.fromarray(a).save(self.d / "a.png")

    def tearDown(self):
        self.t.cleanup()

    def build(self, name, *extra):
        run("build", self.d / "a.png", "--width", 40, "--name", name, "--out", self.d, *extra)
        return self.d / f"{name}.3mf"

    def test_build_verify_orientation(self):
        for view in ("top", "plate"):
            m = self.build(view, "--view", view, "--border", 0)
            self.assertTrue(json.loads(run("verify", m).stdout)["ok"])
            for kind in ("backlit", "verify"):
                im = np.asarray(Image.open(self.d / f"{view}-{kind}.png").convert("RGB")).astype(int)
                h, w, _ = im.shape
                p = im[h // 4, w // 5]
                self.assertGreater(p[0] - p[1], 60, (view, kind))
                self.assertLess(im[h * 5 // 6, w * 4 // 5].max(), 90)
            magenta, _ = litho.read_3mf(m)[0][2]
            left = magenta[:, 0].mean() < 20  # 造形台座標。plateは鏡像
            self.assertEqual(left, view == "top"); self.assertGreater(magenta[:, 1].min(), 10)

    def test_verify_detects_gap(self):
        m = self.build("x"); bad = self.d / "bad.3mf"
        with zipfile.ZipFile(m) as z, zipfile.ZipFile(bad, "w") as o:
            for n in z.namelist():
                b = z.read(n)
                if n.endswith(".model"):
                    s = b.decode(); i = s.index('name="Magenta" pid'); j = s.index("</object>", i)
                    b = (s[:i] + s[i:j].replace('z="0.2', 'z="0.28') + s[j:]).encode()
                o.writestr(n, b)
        self.assertEqual(run("verify", bad, ok=False).returncode, 1)

    def test_fit_recovers_known_filaments(self):
        truth = {"Black": (.12, .12, .12), "Magenta": (2., .25, 1.), "Cyan": (.4, 1.1, 2.5), "Yellow": (5., 3., .5)}
        run("wedge", "--out", self.d)
        rows = list(csv.DictReader((self.d / "wedge.csv").read_text("utf-8").splitlines()))
        T = lambda d, td: 10 ** (-np.asarray(d) / np.asarray(td))
        for r in rows:
            n = float(r["step"])
            if r["filament"] == "White":
                v = .9 * T(n + .7, 3.) * np.ones(3)
            else:
                cs = r["filament"].split("+"); v = .9 * T(.2 + .7 - len(cs) * n * .1, 3.) * np.ones(3)
                for c in cs:
                    v = v * T(n * .1, truth[c])
            r.update(zip("RGB", (litho.to_srgb(v) * 255).round(2)))
        with open(self.d / "m.csv", "w", newline="") as f:
            w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
        run("fit", self.d / "m.csv", "--out", self.d / "p.json")
        pal = litho.Palette(self.d / "p.json")
        self.assertAlmostEqual(pal.td, 3., delta=.05)
        for i, n in enumerate(pal.names[1:], 1):
            np.testing.assert_allclose(pal.color(i, .3), T(.3, truth[n]), atol=.02)

    def test_diagonals_removed(self):
        a = np.random.default_rng(1).integers(0, 3, (40, 40)); b, _ = litho.fix_diagonals(a)
        p, q, r, s = b[:-1, :-1], b[:-1, 1:], b[1:, :-1], b[1:, 1:]
        self.assertEqual(int((((p == s) & (p != q) & (p != r)) | ((q == r) & (q != p) & (q != s))).sum()), 0)


if __name__ == "__main__":
    unittest.main()
