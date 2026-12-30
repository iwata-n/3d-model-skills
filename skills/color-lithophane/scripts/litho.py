#!/usr/bin/env python3
"""カラーリトファン生成・検証・校正 CLI。

  build   画像 → 色別パーツの3MF、透過予測、レポート
  verify  3MFを読み戻し、全層の隙間・重なり・予測色を検査
  gcode   スライス結果の押出経路を塗り、色抜けと仕上がりを推定
  wedge   校正用ステップ板の3MFと測色記入用CSV
  fit     測色CSV → パレットJSON

造形台に平置き、下から [白ベース][色ブロック N層][白の起伏] の順に積む。
"""
import argparse, csv, itertools, json, math, sys, zipfile
from pathlib import Path
from xml.sax.saxutils import quoteattr
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image, ImageDraw, ImageOps
from manifold3d import CrossSection, JoinType, Manifold, Mesh, OpType

HERE = Path(__file__).resolve().parent
DEFAULT_PALETTE = HERE.parent / "assets/palette-bambu-pla-basic.json"
WHITE = 0  # ラベル0は常に白。1以降はパレットの並び順。


# ---------- 色 ----------
def to_linear(s):
    s = np.asarray(s, float)
    return np.where(s <= .04045, s / 12.92, ((s + .055) / 1.055) ** 2.4)


def to_srgb(l):
    l = np.clip(l, 0, 1)
    return np.where(l <= .0031308, l * 12.92, 1.055 * l ** (1 / 2.4) - .055)


M1 = np.array([[.4122214708, .5363325363, .0514459929],
               [.2119034982, .6806995451, .1073969566],
               [.0883024619, .2817188376, .6299787005]])
M2 = np.array([[.2104542553, .7936177850, -.0040720468],
               [1.9779984951, -2.4285922050, .4505937099],
               [.0259040371, .7827717662, -.8086757660]])


def oklab(rgb_linear):
    return np.cbrt(np.maximum(rgb_linear @ M1.T, 0)) @ M2.T


class Palette:
    def __init__(self, path, names=None):
        self.raw = json.loads(Path(path).read_text("utf-8"))
        self.td = float(self.raw["white"]["td_mm"])
        self.fils = self.raw["filaments"]
        if names:
            by = {f["name"].lower(): f for f in self.fils}
            missing = [n for n in names if n.lower() not in by]
            if missing:
                sys.exit(f"パレットにない色: {missing} / 使用可能: {[f['name'] for f in self.fils]}")
            self.fils = [f for f in self.fils if f["name"].lower() in {n.lower() for n in names}]
        self.names = ["White"] + [f["name"] for f in self.fils]
        self.hex = [self.raw["white"]["hex"]] + [f["hex"] for f in self.fils]

    def white(self, d):
        return 10 ** (-np.asarray(d, float) / self.td)

    def color(self, i, d):
        """フィラメントi(1始まり)、厚さd mmの線形RGB透過率。対数領域で補間、範囲外は末尾の傾きで延長。"""
        f = self.fils[i - 1]
        x = np.array([0] + f["d_mm"], float)
        y = np.vstack([np.zeros(3), np.log(np.maximum(to_linear(np.array(f["srgb"]) / 255), .002))])
        y = np.minimum.accumulate(y, axis=0)
        if d <= x[-1]:
            return np.exp([np.interp(d, x, y[:, c]) for c in range(3)])
        return np.exp(y[-1] + (y[-1] / x[-1]) * (d - x[-1]))


# ---------- 積層の候補 ----------
def combos(pal, n_layers, lh):
    k = len(pal.fils)
    cs = np.array([c for c in itertools.product(range(n_layers + 1), repeat=k) if sum(c) <= n_layers])
    t = np.ones((len(cs), 3))
    for i in range(k):
        lut = np.array([pal.color(i + 1, j * lh) for j in range(n_layers + 1)])
        t *= lut[cs[:, i]]
    pad = n_layers - cs.sum(1)
    return cs, t * pal.white(pad * lh)[:, None]


def layer_labels(cs, n_layers):
    """候補ごとの下から順の色ラベル [候補, 層]。"""
    out = np.zeros((len(cs), n_layers), np.uint8)
    for r, c in enumerate(cs):
        seq = [i + 1 for i, n in enumerate(c) for _ in range(n)]
        out[r, :len(seq)] = seq
    return out


def fix_diagonals(lab):
    """対角だけで接する同色を解消。点接触は非多様体辺と押出の途切れの原因になる。"""
    lab, n = lab.copy(), 0
    for _ in range(20):
        a, b, c, d = lab[:-1, :-1], lab[:-1, 1:], lab[1:, :-1], lab[1:, 1:]
        ys, xs = np.nonzero(((a == d) & (a != b) & (a != c)) | ((b == c) & (b != a) & (b != d)))
        if not len(ys):
            break
        used = np.zeros(lab.shape, bool)
        for y, x in zip(ys, xs):
            if used[y:y + 2, x:x + 2].any():
                continue
            used[y:y + 2, x:x + 2] = True
            q = lab[y:y + 2, x:x + 2]
            if q[0, 0] == q[1, 1]:
                q[0, 1] = q[0, 0]
            else:
                q[0, 0] = q[0, 1]
            n += 1
    return lab, n


# ---------- 形状 ----------
def mask_solid(mask, px, z0, z1):
    """画素マスク(行0=画像上端)を z0..z1 の閉じた立体へ。"""
    h, _ = mask.shape
    rects = []
    for r in range(h):
        m = np.concatenate([[0], mask[r].astype(np.int8), [0]])
        e = np.diff(m)
        for a, b in zip(np.nonzero(e == 1)[0], np.nonzero(e == -1)[0]):
            y0, y1 = (h - 1 - r) * px, (h - r) * px
            rects.append([[a * px, y0], [b * px, y0], [b * px, y1], [a * px, y1]])
    if not rects:
        return None
    m = Manifold.extrude(CrossSection(rects), z1 - z0).translate((0, 0, z0)).to_mesh()
    return np.asarray(m.vert_properties)[:, :3].astype(float), np.asarray(m.tri_verts).astype(int)


def relief_solid(height, px, z0):
    """画素中心に高さを置いた起伏。外周は端の値で延長。底面はz0の平面。"""
    h, w = height.shape
    g = np.pad(np.flipud(height), 1, mode="edge")
    xs = np.concatenate([[0], (np.arange(w) + .5) * px, [w * px]])
    ys = np.concatenate([[0], (np.arange(h) + .5) * px, [h * px]])
    X, Y = np.meshgrid(xs, ys)
    n, nx, ny = X.size, len(xs), len(ys)
    V = np.vstack([np.c_[X.ravel(), Y.ravel(), z0 + g.ravel()], np.c_[X.ravel(), Y.ravel(), np.full(n, z0)]])
    i = np.arange(n).reshape(ny, nx)
    a, b, c, d = (q.ravel() for q in (i[:-1, :-1], i[:-1, 1:], i[1:, 1:], i[1:, :-1]))
    F = [np.c_[a, b, c], np.c_[a, c, d], np.c_[a, c, b] + n, np.c_[a, d, c] + n]
    ring = np.concatenate([i[0, :-1], i[:-1, -1], i[-1, :0:-1], i[:0:-1, 0]])
    nxt = np.roll(ring, -1)
    F += [np.c_[ring, ring + n, nxt + n], np.c_[ring, nxt + n, nxt]]
    return V, np.vstack(F)


def volume(V, F):
    t = V[F]
    return float(np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6)


def closed(F):
    e = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]).astype(np.int64)
    k = int(F.max()) + 1
    fwd, rev = np.sort(e[:, 0] * k + e[:, 1]), np.sort(e[:, 1] * k + e[:, 0])
    return bool(len(np.unique(fwd)) == len(fwd) and np.array_equal(fwd, rev))


def merge(parts):
    V, F, o = [], [], 0
    for v, f in parts:
        V.append(v); F.append(f + o); o += len(v)
    return np.vstack(V), np.vstack(F)


def assemble(label_layers, relief, a):
    """label_layers [層, H, W]、relief [h, w] mm → 色別メッシュ。"""
    base, lh, P = a.base, a.layer, {}
    H, W = label_layers.shape[1:]
    full = np.ones((H, W), bool)
    P[WHITE] = [mask_solid(full, a.color_px, 0, base)]
    for k, lab in enumerate(label_layers):
        for c in np.unique(lab):
            P.setdefault(int(c), []).append(mask_solid(lab == c, a.color_px, base + k * lh, base + (k + 1) * lh))
    P[WHITE].append(relief_solid(relief, a.white_px, base + len(label_layers) * lh))
    return {c: merge(v) for c, v in P.items()}


# ---------- 3MF ----------
NS = "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"


def write_3mf(path, parts, pal, a, title, meta):
    """parts: {ラベル: (V, F)}。フィラメント番号 = ラベル+1 (白=1)。"""
    order = sorted(parts)
    size = np.max([v.max(0) for v, _ in parts.values()], axis=0)
    cx, cy = a.bed[0] / 2 - size[0] / 2, a.bed[1] / 2 - size[1] / 2
    o = ['<?xml version="1.0" encoding="UTF-8"?>\n'
         f'<model unit="millimeter" xml:lang="ja-JP" xmlns="{NS}" '
         'xmlns:BambuStudio="http://schemas.bambulab.com/package/2021">\n']
    if a.settings_from:  # 設定一式があるときだけBambuプロジェクトとして扱わせる
        with zipfile.ZipFile(a.settings_from) as z:
            app = ET.fromstring(z.read("3D/3dmodel.model")).find(f"{{{NS}}}metadata[@name='Application']").text
        o.append(f' <metadata name="Application">{app}</metadata>\n <metadata name="BambuStudio:3mfVersion">1</metadata>\n')
    o.append(f' <metadata name="Title">{title}</metadata>\n <resources>\n  <basematerials id="100">\n')
    o += [f'   <base name={quoteattr(pal.names[c])} displaycolor="{pal.hex[c]}"/>\n' for c in range(len(pal.names))]
    o.append("  </basematerials>\n")
    for i, c in enumerate(order):
        V, F = parts[c]
        o.append(f'  <object id="{i + 1}" type="model" name={quoteattr(pal.names[c])} pid="100" pindex="{c}"><mesh><vertices>\n')
        o.append("".join(f'<vertex x="{x:.4f}" y="{y:.4f}" z="{z:.4f}"/>\n' for x, y, z in V))
        o.append("</vertices><triangles>\n")
        o.append("".join(f'<triangle v1="{x}" v2="{y}" v3="{z}"/>\n' for x, y, z in F))
        o.append("</triangles></mesh></object>\n")
    top = len(order) + 1
    o.append(f'  <object id="{top}" type="model" name={quoteattr(title)}><components>\n')
    o += [f'   <component objectid="{i + 1}"/>\n' for i in range(len(order))]
    o.append(f'  </components></object>\n </resources>\n <build><item objectid="{top}" '
             f'transform="1 0 0 0 1 0 0 0 1 {cx:.4f} {cy:.4f} 0" printable="1"/></build>\n</model>\n')
    ms = [f'<?xml version="1.0" encoding="UTF-8"?>\n<config>\n <object id="{top}">\n'
          f'  <metadata key="name" value={quoteattr(title)}/>\n  <metadata key="extruder" value="1"/>\n']
    for i, c in enumerate(order):
        ms.append(f'  <part id="{i + 1}" subtype="normal_part">\n   <metadata key="name" value={quoteattr(pal.names[c])}/>\n'
                  '   <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>\n'
                  f'   <metadata key="extruder" value="{c + 1}"/>\n  </part>\n')
    ms.append(f' </object>\n <plate>\n  <metadata key="plater_id" value="1"/>\n  <model_instance>\n'
              f'   <metadata key="object_id" value="{top}"/>\n   <metadata key="instance_id" value="0"/>\n'
              '  </model_instance>\n </plate>\n</config>\n')
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", '<?xml version="1.0" encoding="UTF-8"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>')
        z.writestr("_rels/.rels", '<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Target="/3D/3dmodel.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>')
        z.writestr("3D/3dmodel.model", "".join(o))
        z.writestr("Metadata/model_settings.config", "".join(ms))
        z.writestr("Metadata/litho.json", json.dumps(meta, ensure_ascii=False, indent=1))
        if a.settings_from:
            z.writestr("Metadata/project_settings.config", project_settings(a, pal))


def project_settings(a, pal):
    """保存済みBambuプロジェクトの設定を土台に、リトファンに効く値だけ差し替える。"""
    with zipfile.ZipFile(a.settings_from) as z:
        cfg = json.loads(z.read("Metadata/project_settings.config"))
    n = len(cfg["filament_colour"])
    if n < len(pal.names):
        sys.exit(f"設定元のフィラメントが{n}色分しかない。{len(pal.names)}色以上のプロジェクトを指定する")
    set_ = dict(layer_height=f"{a.layer:g}", initial_layer_print_height=f"{a.base:g}",
                sparse_infill_density="100%", sparse_infill_pattern="zig-zag", wall_loops="1",
                enable_support="0", ironing_type="no ironing", enable_prime_tower="1",
                timelapse_type="0")
    cfg.update({k: v for k, v in set_.items() if k in cfg})
    cfg["filament_colour"] = [h.upper() for h in pal.hex] + cfg["filament_colour"][len(pal.hex):]
    for k in ("wipe_tower_x", "wipe_tower_y"):
        if k in cfg:
            cfg[k] = cfg[k][:1]
    if a.tower:
        cfg["wipe_tower_x"], cfg["wipe_tower_y"] = [f"{a.tower[0]:g}"], [f"{a.tower[1]:g}"]
    return json.dumps(cfg, ensure_ascii=False, indent=1)


def read_3mf(path):
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("3D/3dmodel.model"))
        meta = json.loads(z.read("Metadata/litho.json"))
    parts = {}
    for ob in root.iter(f"{{{NS}}}object"):
        m = ob.find(f"{{{NS}}}mesh")
        if m is None:
            continue
        V = np.array([[float(v.get(k)) for k in "xyz"] for v in m.iter(f"{{{NS}}}vertex")])
        F = np.array([[int(t.get(k)) for k in ("v1", "v2", "v3")] for t in m.iter(f"{{{NS}}}triangle")])
        parts[int(ob.get("pindex"))] = (V, F)
    return parts, meta


def tone(img_lin, lo, sat, gamma):
    """画像の明度0..1を、造形で出せる明度 lo..1 に写す。黒つぶれより階調を優先。"""
    lab = oklab(img_lin)
    lab[..., 0] = lo + (1 - lo) * np.clip(lab[..., 0], 0, 1) ** gamma
    lab[..., 1:] *= sat
    return lab


def pick_combos(cand, target, smooth):
    """色画素ごとの積層を選ぶ。cand [候補, 白段, 3]、target [H, W, 3]。

    最小の色差だけで選ぶと、なだらかな階調で僅差の候補が交互に並び縞になる。
    隣と違う積層を選ぶたびに smooth^2 を加算し、差が小さい所では隣にそろえる。
    """
    H, W, _ = target.shape
    pts, flat = target.reshape(-1, 3), cand.reshape(-1, 3)
    cost = np.empty((len(pts), len(cand)), np.float32)
    for s in range(0, len(pts), 1024):
        q = pts[s:s + 1024]
        d = (q ** 2).sum(1)[:, None] + (flat ** 2).sum(1)[None] - 2 * q @ flat.T
        cost[s:s + 1024] = d.reshape(len(q), *cand.shape[:2]).min(2)
    cost = cost.reshape(H, W, -1)
    lab = cost.argmin(-1)
    if smooth <= 0:
        return lab
    yy, xx = np.mgrid[:H, :W]
    for it in range(24):
        old = lab.copy()
        for par in (0, 1):  # 市松に更新して振動を防ぐ
            vote = np.zeros(cost.shape, np.uint8)
            for dy, dx in ((0, 1), (0, -1), (1, 0), (-1, 0)):
                y, x = np.clip(yy + dy, 0, H - 1), np.clip(xx + dx, 0, W - 1)
                np.add.at(vote, (yy, xx, lab[y, x]), 1)
            new = (cost + smooth ** 2 * (4 - vote.astype(np.float32))).argmin(-1)
            lab = np.where((yy + xx) % 2 == par, new, lab)
        if (lab == old).all():
            break
    return lab


# ---------- build ----------
def cmd_build(a):
    pal = Palette(a.palette, a.colors)
    f = round(a.color_px / a.white_px)
    if f < 1 or abs(f * a.white_px - a.color_px) > 1e-6:
        sys.exit("--color-px は --white-px の整数倍にする")
    im = ImageOps.exif_transpose(Image.open(a.image)).convert("RGBA")
    bg = Image.new("RGBA", im.size, "white"); bg.alpha_composite(im); im = bg.convert("RGB")
    W = max(2, round(a.width / a.color_px)); H = max(2, round(a.width * im.height / im.width / a.color_px))
    if W * a.color_px > a.bed[0] or H * a.color_px > a.bed[1]:
        sys.exit(f"{W * a.color_px:g}×{H * a.color_px:g} mm は造形範囲 {a.bed} を超える")
    if im.width < W * f:
        print(f"注意: 画像の横{im.width}pxは造形の横{W * f}画素より粗い", file=sys.stderr)

    def shrink(w, h):  # 線形光で縮小し、細部の明るさを保つ
        lin = to_linear(np.asarray(im, float) / 255)
        return np.dstack([np.asarray(Image.fromarray(lin[..., c].astype(np.float32)).resize((w, h), Image.BOX)) for c in range(3)])
    fine, coarse = shrink(W * f, H * f), shrink(W, H)
    if a.view == "plate":
        fine, coarse = fine[:, ::-1], coarse[:, ::-1]

    lh, N = a.layer, a.color_layers
    lo_n, hi_n = max(1, round(a.white_min / lh)), round(a.white_max / lh)
    if hi_n < lo_n:
        sys.exit("--white-max は --white-min 以上にする")
    levels = np.arange(lo_n, hi_n + 1)
    cs, tc = combos(pal, N, lh)
    ref = pal.white(N * lh + levels[0] * lh)  # 最も明るい白を1とする
    trans = tc[:, None, :] * pal.white(levels * lh)[None, :, None] / ref
    lab_all = oklab(trans)
    lo = float(lab_all[..., 0].min()) if a.black_l is None else a.black_l

    combo = pick_combos(lab_all, tone(coarse, lo, a.saturation, a.gamma), a.smooth / 100)
    b = round(a.border / a.color_px)
    if b:
        ring = np.ones((H, W), bool); ring[b:-b, b:-b] = False
        combo[ring] = int(np.nonzero(cs.sum(1) == 0)[0][0])
    combo, nfix = fix_diagonals(combo)
    # 色が決まった後、細かい画素ごとに白の厚さを選び直す
    target = tone(fine, lo, a.saturation, a.gamma)
    cf = np.repeat(np.repeat(combo, f, 0), f, 1)
    lev = ((lab_all[cf] - target[:, :, None]) ** 2).sum(-1).argmin(-1)
    if b:
        lev[np.repeat(np.repeat(ring, f, 0), f, 1)] = len(levels) - 1
    relief = levels[lev] * lh

    labels = layer_labels(cs, N)[combo].transpose(2, 0, 1)
    labels = np.stack([fix_diagonals(l)[0] for l in labels])
    parts = assemble(labels, relief, a)

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    stem = a.name or Path(a.image).stem
    meta = dict(kind="color-lithophane", base=a.base, layer=lh, color_layers=N, color_px=a.color_px,
                white_px=a.white_px, view=a.view, colors=pal.names, size_px=[W, H], border=b,
                tone=dict(black_l=lo, saturation=a.saturation, gamma=a.gamma, smooth=a.smooth),
                palette=pal.raw)
    write_3mf(out / f"{stem}.3mf", parts, pal, a, stem, meta)
    pred = lab_pred = trans[cf, lev]
    inner = np.s_[b * f:H * f - b * f, b * f:W * f - b * f]
    dE = np.sqrt(((oklab(lab_pred) - target) ** 2).sum(-1))[inner] * 100
    total = a.base + N * lh + float(relief.max())
    rep = dict(size_mm=[round(W * a.color_px, 2), round(H * a.color_px, 2), round(total, 3)],
               thickness_min_mm=round(a.base + N * lh + float(relief.min()), 3),
               calibrated=bool(pal.raw.get("calibrated")), darkest_L=round(lo, 3),
               contrast_white_only=round(float(pal.white(levels[0] * lh) / pal.white(levels[-1] * lh)), 2),
               dE_ok_vs_tone_target=dict(mean=round(float(dE.mean()), 2), p95=round(float(np.percentile(dE, 95)), 2)),
               diagonal_fixes=nfix, combos_used=int(len(np.unique(combo))),
               changes_in_color_block=int(sum(len(np.unique(l)) for l in labels)),
               parts={pal.names[c]: dict(volume_cm3=round(volume(*m) / 1000, 3), closed=closed(m[1]), triangles=len(m[1]))
                      for c, m in sorted(parts.items())})
    (out / f"{stem}-report.json").write_text(json.dumps(rep, ensure_ascii=False, indent=1), "utf-8")

    def flip(x):  # 鑑賞者から見た向きに戻す
        return x[:, ::-1] if a.view == "plate" else x
    save = lambda n, x: Image.fromarray((np.clip(flip(x), 0, 1) * 255).round().astype(np.uint8)).save(out / f"{stem}-{n}.png")
    save("backlit", to_srgb(pred))
    save("relief", (relief - relief.min()) / max(np.ptp(relief), 1e-9))
    hexrgb = np.array([[int(h[i:i + 2], 16) for i in (1, 3, 5)] for h in pal.hex]) / 255
    save("color-layers", np.concatenate([hexrgb[l] for l in (labels[:, :, ::-1] if a.view == "plate" else labels)], 0)
         if a.view == "top" else np.concatenate([hexrgb[l] for l in labels], 0))
    print(json.dumps(rep, ensure_ascii=False, indent=1))
    if not rep["calibrated"]:
        print("注意: 未校正パレット。予測色は目安で、実物との差は wedge / fit で詰める", file=sys.stderr)
    if not all(p["closed"] for p in rep["parts"].values()):
        sys.exit(1)


# ---------- verify ----------
def solids_of(parts):
    return {c: Manifold(Mesh(v.astype(np.float32), f.astype(np.uint32))) for c, (v, f) in parts.items()}


def slice_mask(sol, z, px, h, w, ss):
    """断面を画素化。大きい輪郭から順に、外周は塗り、穴は抜く。ss倍の格子の中央を読む。"""
    im = Image.new("1", (w * ss, h * ss)); d = ImageDraw.Draw(im)
    polys = [np.asarray(p) for p in sol.slice(float(z)).to_polygons()]
    area = [float(np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])) / 2 for p in polys]
    for i in np.argsort([-abs(q) for q in area]):
        d.polygon([(x * ss / px - .5, h * ss - y * ss / px - .5) for x, y in polys[i]], fill=int(area[i] > 0))
    acc = np.asarray(im)
    return acc[ss // 2::ss, ss // 2::ss]


def cmd_verify(a):
    parts, m = read_3mf(a.model)
    lh, base, N = m["layer"], m["base"], m["color_layers"]
    s = 2  # 白画素あたりの標本数
    W, H = m["size_px"]; f = round(m["color_px"] / m["white_px"])
    w, h, px = W * f * s, H * f * s, m["white_px"] / s
    top = max(v[:, 2].max() for v, _ in parts.values())
    zs = [base / 2] + [base + (k + .5) * lh for k in range(round((top - base) / lh))]
    solids = solids_of(parts)
    bad = [m["colors"][c] for c, s_ in solids.items() if s_.status().name != "NoError"]
    pal = Palette.__new__(Palette)
    pal.raw, pal.td = m["palette"], float(m["palette"]["white"]["td_mm"])
    keep = set(m["colors"]); pal.fils = [x for x in pal.raw["filaments"] if x["name"] in keep]
    depth = {c: np.zeros((h, w)) for c in parts}
    gap = overlap = floating = 0.
    below = None
    for k, z in enumerate(zs):
        cuts = [sol.slice(float(z)) for sol in solids.values()]
        union = CrossSection.batch_boolean(cuts, OpType.Add)
        overlap += sum(c.area() for c in cuts) - union.area()
        if k <= N:
            gap += W * H * m["color_px"] ** 2 - union.area()
        if below is not None:  # 白画素の半分（線幅の約半分）までのせり出しは支えありとみなす
            floating += (union - below.offset(m["white_px"] / 2, JoinType.Miter)).area()
        below = union
        for c, sol in solids.items():
            depth[c] += slice_mask(sol, z, px, h, w, 4) * (base if k == 0 else lh)
    t = pal.white(depth.pop(WHITE))[..., None] * np.ones(3)
    for c, d in depth.items():
        u, inv = np.unique(np.round(d, 5), return_inverse=True)
        t = t * np.array([pal.color(c, x) for x in u])[inv.reshape(d.shape)]
    t /= np.percentile(t, 99.9)
    if m["view"] == "plate":
        t = t[:, ::-1]
    Image.fromarray((to_srgb(t) * 255).round().astype(np.uint8)).save(Path(a.model).with_name(Path(a.model).stem + "-verify.png"))
    r = dict(layers=len(zs), gap_mm2=round(gap, 4), overlap_mm2=round(overlap, 4), floating_mm2=round(floating, 4), invalid_meshes=bad)
    r["ok"] = max(abs(gap), abs(overlap), floating) < .05 and not bad
    print(json.dumps(r, ensure_ascii=False, indent=1))
    sys.exit(0 if r["ok"] else 1)


# ---------- G-code 照合 ----------
def gcode_layers(path):
    """(層番号, 層厚, [(フィラメント0始まり, 線幅, 点列)]) を順に返す。相対E、G1/G2/G3対応。"""
    x = y = 0.; tool, width, feat, k, lh = 0, .42, "", -1, 0.
    strokes, cur = [], []

    def flush():
        nonlocal cur
        if len(cur) > 1 and feat not in ("Prime tower", "Custom", "Flush"):
            strokes.append((tool, width, cur))
        cur = []
    rel = False
    for line in open(path, encoding="utf-8", errors="replace"):
        if line[0] == ";":
            t = line[1:].strip()
            if t == "CHANGE_LAYER":
                flush()
                if k >= 0:
                    yield k, lh, strokes
                strokes, k = [], k + 1
            elif t.startswith("LAYER_HEIGHT:") and not strokes:
                lh = float(t.split(":")[1])
            elif t.startswith("FEATURE:"):
                flush(); feat = t[8:].strip()
            elif t.startswith("LINE_WIDTH:"):
                flush(); width = float(t.split(":")[1])
            continue
        w = line.split(";")[0].split()
        if not w:
            continue
        if w[0] == "M83":
            rel = True
        elif w[0][0] == "T" and w[0][1:].isdigit():
            flush()
            if int(w[0][1:]) < 100:
                tool = int(w[0][1:])
        elif w[0] in ("G0", "G1", "G2", "G3"):
            v = {q[0]: float(q[1:]) for q in w[1:] if len(q) > 1 and q[0] in "XYEIJ"}
            nx, ny = v.get("X", x), v.get("Y", y)
            if v.get("E", 0) > 0 and (nx, ny) != (x, y):
                cur = cur or [(x, y)]
                if w[0] in ("G2", "G3"):
                    cx, cy = x + v.get("I", 0), y + v.get("J", 0)
                    r = math.hypot(x - cx, y - cy)
                    a0, a1 = math.atan2(y - cy, x - cx), math.atan2(ny - cy, nx - cx)
                    da = (a1 - a0) % (2 * math.pi) if w[0] == "G3" else -((a0 - a1) % (2 * math.pi))
                    n = max(2, int(abs(da) * r / .1))
                    cur += [(cx + r * math.cos(a0 + da * i / n), cy + r * math.sin(a0 + da * i / n)) for i in range(1, n)]
                cur.append((nx, ny))
            else:
                flush()
            x, y = nx, ny
    flush()
    if k >= 0:
        yield k, lh, strokes
    if not rel:
        sys.exit("相対E(M83)のG-codeのみ対応")


def cmd_gcode(a):
    """押出線を塗って、意図した色が出ているかと、完成時の透過像を推定する。"""
    parts, m = read_3mf(a.model)
    with zipfile.ZipFile(a.model) as z:
        item = ET.fromstring(z.read("3D/3dmodel.model")).find(f".//{{{NS}}}item")
    ox, oy = [float(q) for q in item.get("transform").split()][9:11]
    q = .05
    W, H = m["size_px"]; cp = m["color_px"]
    w, h = round(W * cp / q), round(H * cp / q)
    pal = Palette.__new__(Palette)
    pal.raw, pal.td = m["palette"], float(m["palette"]["white"]["td_mm"])
    pal.fils = [f for f in pal.raw["filaments"] if f["name"] in m["colors"]]
    solids = solids_of(parts)
    depth = np.zeros((len(m["colors"]), h, w), np.float32)
    empty = wrong = total = lost = cells = nl = 0; z = 0.; rows = []; f = round(cp / q)
    for k, lh, strokes in gcode_layers(a.gcode):
        img = Image.new("L", (w, h), 255); d = ImageDraw.Draw(img)
        for tool, width, pts in strokes:
            d.line([((x - ox) / q, h - (y - oy) / q) for x, y in pts], fill=tool, width=max(1, math.ceil(width / q)))
        got = np.asarray(img)
        want = np.full((h, w), 255, np.uint8)
        for c, sol in solids.items():
            want[slice_mask(sol, z + lh / 2, q, h, w, 1)] = c
        z += lh; nl += 1
        for c in range(len(depth)):
            depth[c] += (got == c) * lh
        on = want != 255
        e, r = int((on & (got == 255)).sum()), int((on & (got != 255) & (got != want)).sum())
        empty += e; wrong += r; total += int(on.sum()); bad = 0
        if m["base"] < z <= m["base"] + m["color_layers"] * m["layer"] + 1e-6:
            cw = want.reshape(H, f, W, f)[:, f // 2, :, f // 2]
            hit = (got.reshape(H, f, W, f) == cw[:, None, :, None]).mean((1, 3))
            sel = (cw != WHITE) & (cw != 255)
            bad = int((hit[sel] < .25).sum()); lost += bad; cells += int(sel.sum())
        rows.append(dict(z=round(z, 3), empty_pct=round(100 * e / max(on.sum(), 1), 2), wrong_pct=round(100 * r / max(on.sum(), 1), 2), lost_color_cells=bad))
    t = pal.white(depth[WHITE])[..., None] * np.ones(3)
    for c in range(1, len(depth)):
        u, inv = np.unique(np.round(depth[c], 4), return_inverse=True)
        t = t * np.array([pal.color(c, x) for x in u])[inv.reshape(h, w)]
    t /= np.percentile(t, 99)
    if m["view"] == "plate":
        t = t[:, ::-1]
    # 肉眼で見る距離のぼけを0.4 mm角の平均で近似
    t = t[:h // 8 * 8, :w // 8 * 8].reshape(h // 8, 8, w // 8, 8, 3).mean((1, 3))
    Image.fromarray((to_srgb(t) * 255).round().astype(np.uint8)).save(a.out)
    print(json.dumps(dict(layers=nl, height_mm=round(z, 3), empty_pct=round(100 * empty / total, 2), wrong_pct=round(100 * wrong / total, 2),
                          lost_color_cells=lost, color_cells=cells, worst=sorted(rows, key=lambda r: -r["empty_pct"] - r["wrong_pct"])[:4]),
                     ensure_ascii=False, indent=1))


# ---------- 校正 ----------
def cmd_wedge(a):
    pal = Palette(a.palette, a.colors)
    N, k = a.color_layers, len(pal.fils)
    tile = round(a.tile / a.color_px)
    pairs = [(i, j) for i in range(1, k + 1) for j in range(i + 1, k + 1)]
    cols = N + 1
    rows = k + math.ceil(len(pairs) / cols) + 1
    lab = np.zeros((N, rows * tile, cols * tile), np.uint8)
    rel = np.full((rows, cols), a.white_min)
    rec = []
    for r in range(k):
        for c in range(cols):
            lab[:c, r * tile:(r + 1) * tile, c * tile:(c + 1) * tile] = r + 1
            rec.append((r, c, pal.names[r + 1], c))
    for q, (i, j) in enumerate(pairs):
        r, c = k + q // cols, q % cols
        sl = np.s_[r * tile:(r + 1) * tile, c * tile:(c + 1) * tile]
        n1 = N // 2
        lab[(slice(0, n1),) + sl] = i; lab[(slice(n1, 2 * n1),) + sl] = j
        rec.append((r, c, f"{pal.names[i]}+{pal.names[j]}", n1))
    steps = np.round(np.linspace(a.white_min, a.white_max, cols) / a.layer) * a.layer
    rel[-1] = steps
    rec += [(rows - 1, c, "White", round(float(d), 3)) for c, d in enumerate(steps)]
    f = round(a.color_px / a.white_px)
    parts = assemble(lab, np.kron(rel, np.ones((tile * f, tile * f))), a)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    meta = dict(kind="wedge", base=a.base, layer=a.layer, color_layers=N, color_px=a.color_px, white_px=a.white_px,
                view="top", colors=pal.names, size_px=[cols * tile, rows * tile], border=0, white_min=a.white_min, palette=pal.raw)
    write_3mf(out / "wedge.3mf", parts, pal, a, "wedge", meta)
    with open(out / "wedge.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); w.writerow("row col filament step R G B".split())
        w.writerows([r + 1, c + 1, n, s, "", "", ""] for r, c, n, s in rec)
    print(f"{out}/wedge.3mf {cols * a.tile:g}×{rows * a.tile:g} mm。行1が上端、列1が左端（起伏側から見た向き）。wedge.csvのR,G,Bに記入する")


def cmd_fit(a):
    base = json.loads(Path(a.palette).read_text("utf-8"))
    rows = [r for r in csv.DictReader(Path(a.csv).read_text("utf-8-sig").splitlines()) if r["R"].strip()]
    lin = lambda r: to_linear(np.array([float(r[c]) for c in "RGB"]) / 255)
    whites = [(float(r["step"]), lin(r)) for r in rows if r["filament"] == "White"]
    if len(whites) < 3:
        sys.exit("White行が3点以上必要")
    clipped = [f"{r['row']}行{r['col']}列" for r in rows if max(float(r[c]) for c in "RGB") >= 254]
    if clipped:
        sys.exit(f"白飛びした測色値: {clipped}。露出を下げて撮り直す")
    d = np.array([w[0] for w in whites]); y = np.log10(np.maximum([w[1].mean() for w in whites], 1e-4))
    slope, icpt = np.polyfit(d, y, 1)
    if slope >= 0:
        sys.exit("厚い白ほど明るい値になっている。行と列の取り違えを確認する")
    td = -1 / slope
    out = dict(source=f"実測 {Path(a.csv).name}", calibrated=True,
               white=dict(base["white"], td_mm=round(td, 3)), filaments=[])
    print(f"White TD {td:.2f} mm、残差 {np.abs(slope * d + icpt - y).max():.3f}（log10）")
    for f in base["filaments"]:
        pts = sorted((int(float(r["step"])), lin(r)) for r in rows if r["filament"] == f["name"])
        if not pts:
            continue
        if pts[0][0] != 0 or len(pts) < 3:
            sys.exit(f"{f['name']}: 0層と2段以上の測色値が必要")
        dd, rgb = [], []
        for n, v in pts[1:]:
            t = v / pts[0][1] * 10 ** (-n * a.layer / td)  # 白の置き換え分を戻す
            dd.append(round(n * a.layer, 4)); rgb.append([round(float(x) * 255, 1) for x in to_srgb(t)])
        out["filaments"].append(dict(name=f["name"], hex=f["hex"], d_mm=dd, srgb=rgb))
    Path(a.out).write_text(json.dumps(out, ensure_ascii=False, indent=1), "utf-8")
    pal = Palette(a.out); idx = {n: i for i, n in enumerate(pal.names)}
    for r in rows:  # 当てはめに使っていない2色重ねで加算則を検算
        if "+" in r["filament"] and all(n in idx for n in r["filament"].split("+")):
            n = int(float(r["step"])); t = np.prod([pal.color(idx[c], n * a.layer) for c in r["filament"].split("+")], 0)
            z = next(lin(q) for q in rows if q["filament"] in idx and float(q["step"]) == 0)
            got = lin(r) / z * pal.white(2 * n * a.layer)
            print(f"{r['filament']}: 予測と実測の差 ΔE_OK×100 = {np.linalg.norm(oklab(t) - oklab(got)) * 100:.1f}")


def main():
    for stream in (sys.stdout, sys.stderr):  # Windowsの既定文字コードで記号が落ちるのを防ぐ
        stream.reconfigure(encoding="utf-8")
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    def geometry(s):
        s.add_argument("--palette", default=str(DEFAULT_PALETTE))
        s.add_argument("--colors", nargs="+", help="使う色名（白は常に使用）。省略時はパレットの全色")
        s.add_argument("--layer", type=float, default=.1, help="積層高さ mm")
        s.add_argument("--base", type=float, default=.2, help="白ベース＝初層の高さ mm")
        s.add_argument("--color-layers", type=int, default=7, help="色ブロックの層数")
        s.add_argument("--color-px", type=float, default=.8, help="色画素 mm。線幅の2倍が目安")
        s.add_argument("--white-px", type=float, default=.4, help="明暗画素 mm。線幅程度")
        s.add_argument("--white-min", type=float, default=.2)
        s.add_argument("--white-max", type=float, default=2.0)
        s.add_argument("--bed", type=float, nargs=2, default=[256, 256])
        s.add_argument("--settings-from", help="設定を引き継ぐ保存済みBambu Studio 3MF")
        s.add_argument("--tower", type=float, nargs=2, help="プライムタワーの左手前XY mm")
        s.add_argument("--out", required=True)
    b = sub.add_parser("build"); b.add_argument("image"); geometry(b)
    b.add_argument("--width", type=float, default=100); b.add_argument("--name")
    b.add_argument("--view", choices=["top", "plate"], default="top", help="鑑賞面。plateは左右反転して出力")
    b.add_argument("--border", type=float, default=2.4, help="最大厚さの白枠 mm")
    b.add_argument("--saturation", type=float, default=1); b.add_argument("--gamma", type=float, default=1)
    b.add_argument("--smooth", type=float, default=1.5, help="積層を隣とそろえる強さ。ΔE_OK×100の単位、0で無効")
    b.add_argument("--black-l", type=float, help="黒を割り当てる明度0..1。省略時は造形可能な最暗値")
    b.set_defaults(fn=cmd_build)
    v = sub.add_parser("verify"); v.add_argument("model"); v.set_defaults(fn=cmd_verify)
    g = sub.add_parser("gcode"); g.add_argument("model"); g.add_argument("gcode")
    g.add_argument("--out", default="gcode-backlit.png"); g.set_defaults(fn=cmd_gcode)
    w = sub.add_parser("wedge"); geometry(w); w.add_argument("--tile", type=float, default=12); w.set_defaults(fn=cmd_wedge)
    t = sub.add_parser("fit"); t.add_argument("csv"); t.add_argument("--out", required=True)
    t.add_argument("--palette", default=str(DEFAULT_PALETTE)); t.add_argument("--layer", type=float, default=.1); t.set_defaults(fn=cmd_fit)
    a = p.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
