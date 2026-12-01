#!/usr/bin/env python3
"""
Asparagopsis morphometrics: MEASUREMENT step (raw measurements only).

Reads one capture folder (written by capture.ijm, checked with review.py):
    manifest.csv                          seq_index, filename, frond, px_per_mm
    thresholds.csv                        stem, frond, sat_min, bright_min, status
    {stem}_frond{n}_crop.png              colour crop (outside the outline blacked out)
    {stem}_frond{n}_mainaxis.txt          main-axis polyline, "x,y" per line
                                          (older captures: _midrib.txt)
    {stem}_frond{n}_stipe.txt             optional: 2 clicks across the stipe
    {stem}_frond{n}_branched.txt          optional: branched-region start/end clicks
                                          (older captures: _bushy.txt)

For each frond it rebuilds the mask from the crop with the approved thresholds and
writes RAW measurements (mm, mm^2) only. Every index -- solidity, circularity,
aspect ratio, branched fraction, peak position, stipe ratios, branched solidity,
branching initiation -- is computed from these in R (analysis/_traits.R), so each
definition lives in one place and a hand-corrected raw value carries through to
every index built from it.

Output columns
    seq_index, filename, frond, px_per_mm
    area_mm2                 tissue area (largest connected piece; all pieces if --bridge-tape-mm)
    hull_area_mm2            convex-hull area of that tissue
    perimeter_mm             outline length
    length_main_axis_mm      length of the traced main axis
    profile_length_mm        length of axis over which widths were sampled (QC only: where it
                             falls well short of the traced length the mask missed part of
                             the frond)
    max/median/mean_width_mm perpendicular widths along the axis (gap-tolerant)
    peak_width_from_base_mm  distance along the traced axis from the base to the widest point
    stipe_width_mm           from the stipe clicks
    branched_length_mm       traced-axis length inside branched segments
    n_branched_segments
    branch_start_mm          base -> first branched-start click
    branched_area_mm2        tissue beside the branched segments
    branched_hull_area_mm2   convex hull of that tissue
    main_axis_direction      base_first / tip_first / unknown. capture.ijm never fixed the
                             drawing direction; the base is the axis end nearer the stipe
                             line. Base-referenced columns above already account for it.
    n_components, qc_flags

Usage
    python measure.py FOLDER [--out results.csv] [--overlay] [--overlay-dir DIR]
                      [--max-gap-mm 1.5] [--max-fill-hole-mm2 1.0] [--bridge-tape-mm 0]
"""
import argparse, glob, os, sys, csv
import numpy as np
from PIL import Image
from scipy import ndimage

# ----------------------- width algorithm (validated) -----------------------
def in_mask(m, x, y):
    xi, yi = int(round(x)), int(round(y))
    if xi < 0 or yi < 0 or xi >= m.shape[1] or yi >= m.shape[0]:
        return False
    return m[yi, xi]

def crossing_width(m, px, py, dx, dy, max_reach, max_gap_px, step=1.0):
    """Full perpendicular crossing through (px,py) along unit (dx,dy).
    Bridges background gaps shorter than max_gap_px; a longer gap stops the march.
    Returns (width_px, endpoint_plus, endpoint_minus) or None if start off-tissue."""
    if not in_mask(m, px, py):
        return None
    def reach(sign):
        last, gap, d = 0.0, 0.0, step
        while d <= max_reach:
            if in_mask(m, px + sign*dx*d, py + sign*dy*d):
                last, gap = d, 0.0
            else:
                gap += step
                if gap > max_gap_px:
                    break
            d += step
        return last
    rp, rm = reach(1), reach(-1)
    return rp + rm, (px + dx*rp, py + dy*rp), (px - dx*rm, py - dy*rm)

def max_perp_width(mask, verts, max_gap_px, samples_per_seg=60):
    """Max full perpendicular crossing along the main-axis polyline. Returns
    (width_px, best_segment_endpoints, profile_widths, profile_dists) where
    profile_dists is each sample's cumulative arc-distance from the base."""
    best, best_seg, profile, dists = 0.0, None, [], []
    diag = float(np.hypot(*mask.shape))
    cum = 0.0
    for i in range(len(verts) - 1):
        x0, y0 = verts[i]; x1, y1 = verts[i+1]
        sx, sy = x1 - x0, y1 - y0
        L = np.hypot(sx, sy)
        if L == 0:
            continue
        pdx, pdy = -sy / L, sx / L            # perpendicular unit vector
        for t in np.linspace(0, 1, samples_per_seg, endpoint=False):
            cx, cy = x0 + t*(x1-x0), y0 + t*(y1-y0)
            r = crossing_width(mask, cx, cy, pdx, pdy, max_reach=diag, max_gap_px=max_gap_px)
            if r:
                profile.append(r[0])
                dists.append(cum + t * L)     # arc distance from base
                if r[0] > best:
                    best, best_seg = r[0], (r[1], r[2], (cx, cy))
        cum += L
    return best, best_seg, profile, dists

# ----------------------- shape descriptors -----------------------
def pixel_arc_positions(region, verts):
    """For every True pixel in region, the arc distance (px from the first axis vertex) of
    its nearest point on the main-axis polyline. Returns (ys, xs, arc)."""
    ys, xs = np.nonzero(region)
    P = np.column_stack([xs + 0.5, ys + 0.5]).astype(float)
    best_d2 = np.full(len(P), np.inf); best_arc = np.zeros(len(P))
    cum = 0.0
    for i in range(len(verts) - 1):
        a = np.asarray(verts[i], float); b = np.asarray(verts[i+1], float)
        ab = b - a; L2 = float(ab @ ab)
        if L2 == 0:
            continue
        t = np.clip(((P - a) @ ab) / L2, 0.0, 1.0)
        proj = a + t[:, None] * ab
        d2 = ((P - proj) ** 2).sum(1)
        better = d2 < best_d2
        best_d2[better] = d2[better]
        best_arc[better] = cum + t[better] * np.sqrt(L2)
        cum += np.sqrt(L2)
    return ys, xs, best_arc

def axis_direction(verts, stipe_line=None, branched_pts=None):
    """Which end of the main axis is the base? capture.ijm never fixed the drawing direction,
    so some axes were traced tip -> base. The stipe-width line is always drawn near the
    base, so the base is the axis end nearer the stipe line. Without a stipe line, fall
    back on the first branched START click lying nearer the base than its END click.
    Returns 'base_first', 'tip_first' or 'unknown'."""
    v0, v1 = np.asarray(verts[0], float), np.asarray(verts[-1], float)
    if stipe_line is not None and len(stipe_line) >= 2:
        c = np.asarray(stipe_line, float).mean(0)
        d0, d1 = np.hypot(*(v0 - c)), np.hypot(*(v1 - c))
        if d0 != d1:
            return "base_first" if d0 < d1 else "tip_first"
    if branched_pts is not None and len(branched_pts) >= 2:
        s0, e0 = np.asarray(branched_pts[0], float), np.asarray(branched_pts[1], float)
        if np.hypot(*(s0 - v0)) + np.hypot(*(e0 - v1)) < np.hypot(*(s0 - v1)) + np.hypot(*(e0 - v0)):
            return "base_first"
        return "tip_first"
    return "unknown"

def polyline_length_px(verts):
    d = np.diff(verts, axis=0)
    return float(np.hypot(d[:,0], d[:,1]).sum())

def hull_area_px(region):
    """Convex-hull area (px^2) of a boolean mask, with every pixel's four corners
    in the hull (as ImageJ), so area / hull area never exceeds 1."""
    from scipy.spatial import ConvexHull
    ys, xs = np.nonzero(region)
    if xs.size < 3:
        return np.nan
    corners = np.array([[0,0],[1,0],[0,1],[1,1]], dtype=float)
    pts = np.column_stack([xs, ys]).astype(float)
    pts = (pts[:, None, :] + corners[None, :, :]).reshape(-1, 2)
    try:
        return float(ConvexHull(pts).volume)      # 2-D: .volume is the polygon area
    except Exception:
        return np.nan


def measure_frond(mask, verts, px_per_mm, max_gap_px, stipe_w_mm=-1.0,
                  branched_pts=None, want_seg=False, keep_all=False, stipe_line=None):
    """Raw measurements for one frond (mm / mm^2). Every index (solidity,
    circularity, ratios, fractions) is computed from these in R (_traits.R)."""
    # 1. frond body: largest connected component, or the whole mask after tape-bridging
    lbl, n = ndimage.label(mask)
    if n == 0:
        return (None, None) if want_seg else None
    if keep_all:
        body = mask.astype(bool)
    else:
        sizes = ndimage.sum(np.ones_like(lbl), lbl, range(1, n+1))
        body = (lbl == (int(np.argmax(sizes)) + 1))
    mm = 1.0 / px_per_mm

    # 2. area, convex-hull area, perimeter (contour length; boundary-pixel count fallback)
    area_px = float(body.sum())
    hull_px = hull_area_px(body)
    perim_px = float((body & ~ndimage.binary_erosion(body)).sum())
    try:
        from skimage import measure as skmeasure
        # pad by one pixel so a frond touching the crop edge gets a closed outline;
        # unpadded, the edge-touching stretch is left out of the perimeter
        contours = skmeasure.find_contours(np.pad(body, 1).astype(float), 0.5)
        if contours:
            c = max(contours, key=len)
            d = np.diff(c, axis=0)
            perim_px = float(np.hypot(d[:, 0], d[:, 1]).sum())
    except Exception:
        pass

    # 3. main-axis length and the perpendicular width profile
    width_px, seg, profile, dists = max_perp_width(body, verts, max_gap_px=max_gap_px)
    length_px = polyline_length_px(verts)
    prof = np.array(profile, dtype=float) if profile else np.array([np.nan])
    direction = axis_direction(verts, stipe_line, branched_pts)

    raw = dict(profile_length_mm=np.nan, peak_width_from_base_mm=np.nan,
               branched_length_mm=np.nan, n_branched_segments=np.nan, branch_start_mm=np.nan,
               branched_area_mm2=np.nan, branched_hull_area_mm2=np.nan)
    branched_region = None
    if len(profile) >= 3 and np.isfinite(prof).any():
        d_arr = np.array(dists, dtype=float)
        order = np.argsort(d_arr)
        d_arr = d_arr[order]; w_arr = prof[order]
        total_len_px = d_arr[-1] - d_arr[0] if d_arr[-1] > d_arr[0] else length_px
        raw["profile_length_mm"] = total_len_px * mm
        # 4. where along the axis the frond is widest, measured from the BASE end of
        #    the traced axis (not from the first sample that hit tissue), so it shares
        #    a frame with length_main_axis_mm. Tip-first traces are flipped.
        peak_px = d_arr[int(np.nanargmax(w_arr))]          # arc distance from trace start
        peak_px = (length_px - peak_px) if direction == "tip_first" else peak_px
        raw["peak_width_from_base_mm"] = min(max(peak_px, 0.0), length_px) * mm

        # 5. branched partition from the start/end clicks, projected onto the axis
        if branched_pts is not None and len(branched_pts) >= 2:
            def project_dist(pt):
                best_d, best_dist, cum = None, np.inf, 0.0
                for i in range(len(verts)-1):
                    a = verts[i]; b = verts[i+1]
                    ab = b - a; L2 = float(ab @ ab)
                    if L2 == 0:
                        continue
                    t = np.clip(float((pt - a) @ ab) / L2, 0, 1)
                    dd = float(np.hypot(*(pt - (a + t*ab))))
                    if dd < best_dist:
                        best_dist, best_d = dd, cum + t*np.sqrt(L2)
                    cum += np.sqrt(L2)
                return best_d if best_d is not None else 0.0

            bd = sorted(project_dist(np.asarray(p, float)) for p in branched_pts)
            # pair consecutively: (0,1),(2,3),...; an odd trailing start runs to the end
            # of the trace (bd are arc distances from the trace start)
            br_len_px, n_seg = 0.0, 0
            for i in range(0, len(bd), 2):
                end = bd[i+1] if i+1 < len(bd) else length_px
                br_len_px += max(0.0, end - bd[i]); n_seg += 1
            raw["branched_length_mm"] = min(br_len_px, length_px) * mm
            raw["n_branched_segments"] = n_seg
            # where branching begins, measured from the base
            bd_base = sorted(length_px - x for x in bd) if direction == "tip_first" else bd
            raw["branch_start_mm"] = min(max(bd_base[0], 0.0), length_px) * mm
            # branched region = body pixels whose nearest axis point lies in a branched segment
            ys_b, xs_b, arc = pixel_arc_positions(body, verts)
            inside = np.zeros(len(arc), dtype=bool)
            for i in range(0, len(bd), 2):
                s1 = bd[i+1] if i+1 < len(bd) else np.inf
                inside |= (arc >= bd[i]) & (arc <= s1)
            branched_region = np.zeros_like(body, dtype=bool)
            branched_region[ys_b[inside], xs_b[inside]] = True
            raw["branched_area_mm2"] = float(branched_region.sum()) * mm * mm
            raw["branched_hull_area_mm2"] = hull_area_px(branched_region) * mm * mm

    # 6. QC flags (unchanged from the manuscript version)
    median_w_px = float(np.nanmedian(prof))
    flags = []
    if median_w_px > 0 and width_px / median_w_px > 6.0:
        flags.append("max_width")              # likely a holdfast/rhizoid crossing
    if length_px > 0 and width_px / length_px > 1.0:
        flags.append("max_width_gt_length")
    if n > 3:
        flags.append("fragmented")

    result = {
        "area_mm2": area_px * mm * mm,
        "hull_area_mm2": hull_px * mm * mm,
        "perimeter_mm": perim_px * mm,
        "length_main_axis_mm": length_px * mm,
        "profile_length_mm": raw["profile_length_mm"],
        "max_width_mm": width_px * mm,
        "median_width_mm": median_w_px * mm,
        "mean_width_mm": float(np.nanmean(prof)) * mm,
        "peak_width_from_base_mm": raw["peak_width_from_base_mm"],
        "stipe_width_mm": float(stipe_w_mm) if stipe_w_mm is not None and stipe_w_mm > 0 else np.nan,
        "branched_length_mm": raw["branched_length_mm"],
        "n_branched_segments": raw["n_branched_segments"],
        "branch_start_mm": raw["branch_start_mm"],
        "branched_area_mm2": raw["branched_area_mm2"],
        "branched_hull_area_mm2": raw["branched_hull_area_mm2"],
        "main_axis_direction": direction,
        "n_components": int(n),
        "qc_flags": ";".join(flags),
    }
    if want_seg:
        return result, (body, verts, seg, profile, branched_pts, branched_region)
    return result

# ----------------------- driver -----------------------
def first_existing(folder, stem, frond, *names):
    """Path of {stem}_frond{n}_{name}.txt for the first name that exists, else None."""
    for nm in names:
        p = os.path.join(folder, f"{stem}_frond{frond}_{nm}.txt")
        if os.path.exists(p):
            return p
    return None


def fmt(v):
    """CSV cell: 10 significant digits for floats (so indices computed in R round
    exactly like the manuscript values), NA for missing."""
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "NA"
    if isinstance(v, float):
        return f"{v:.10g}"
    return str(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", help="capture folder (manifest.csv, thresholds.csv, crops, traces)")
    ap.add_argument("--max-gap-mm", type=float, default=1.5,
                    help="bridge perpendicular gaps shorter than this (mm)")
    ap.add_argument("--overlay", action="store_true",
                    help="save a PNG per frond showing mask + main axis + widest crossing")
    ap.add_argument("--max-fill-hole-mm2", type=float, default=1.0,
                    help="fill only interior holes SMALLER than this (mm^2) — patches "
                         "threshold speckle while leaving between-branch gaps open so "
                         "area = true tissue. Set 0 to disable hole-filling entirely.")
    ap.add_argument("--bridge-tape-mm", type=float, default=0.0,
                    help="bridge thin gaps up to ~this width (mm) via morphological "
                         "close — reconnects frond pieces severed by tape strips. "
                         "0 = off (default). Try 0.5-1.5 on taped specimens.")
    ap.add_argument("--out", default=None,
                    help="where to write measurements.csv (default: inside the folder). "
                         "run_measure_all.py uses this so the original batch folders are never overwritten.")
    ap.add_argument("--overlay-dir", default=None,
                    help="where to save overlay PNGs when --overlay is on (default: inside the folder)")
    args = ap.parse_args()

    man_path = os.path.join(args.folder, "manifest.csv")
    if not os.path.exists(man_path):
        sys.exit("No manifest.csv in " + args.folder)

    rows = []
    with open(man_path) as f:
        header = f.readline()
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(",")
            seq, filename, frond, ppm = parts[0], parts[1], parts[2], float(parts[3])
            rows.append((seq, filename, frond, ppm))

    # load approved thresholds from review.py
    thr_path = os.path.join(args.folder, "thresholds.csv")
    if not os.path.exists(thr_path):
        sys.exit("No thresholds.csv — run review.py first to set thresholds.")
    thresholds = {}
    with open(thr_path) as tf:
        tr = csv.reader(tf); next(tr, None)
        for row in tr:
            if len(row) >= 5:
                thresholds[(row[0], row[1])] = (int(row[2]), int(row[3]), row[4])

    def hsv_channels(rgb):
        mx = rgb.max(-1); mn = rgb.min(-1)
        sat = np.where(mx == 0, 0, (mx - mn) / np.where(mx == 0, 1, mx))
        return (sat*255).astype(np.int16), (mx*255).astype(np.int16)

    out_path = args.out or os.path.join(args.folder, "measurements.csv")
    if os.path.dirname(out_path):
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
    cols = ["seq_index", "filename", "frond", "px_per_mm",
            "area_mm2", "hull_area_mm2", "perimeter_mm",
            "length_main_axis_mm", "profile_length_mm",
            "max_width_mm", "median_width_mm", "mean_width_mm", "peak_width_from_base_mm",
            "stipe_width_mm", "branched_length_mm", "n_branched_segments", "branch_start_mm",
            "branched_area_mm2", "branched_hull_area_mm2",
            "main_axis_direction", "n_components", "qc_flags"]
    with open(out_path, "w") as out:
        out.write(",".join(cols) + "\n")
        for seq, filename, frond, ppm in rows:
            stem = os.path.splitext(filename)[0]
            crop_p = os.path.join(args.folder, f"{stem}_frond{frond}_crop.png")
            mid_p  = first_existing(args.folder, stem, frond, "mainaxis", "midrib")
            key = (stem, frond)
            if not (os.path.exists(crop_p) and mid_p):
                print(f"  MISSING files for {stem} frond {frond} — skipping")
                continue
            if key not in thresholds:
                print(f"  NO THRESHOLD for {stem} frond {frond} — run review.py; skipping")
                continue
            sat_min, bright_min, status = thresholds[key]
            if status == "skipped":
                print(f"  [{seq}] {stem} frond {frond}: flagged unusable in review — skipping")
                continue
            # build the mask from the color crop using the approved cutoffs
            rgb = np.asarray(Image.open(crop_p).convert("RGB")).astype(float)/255.0
            nonblack = rgb.max(-1) > (10/255.0)
            sat_ch, val_ch = hsv_channels(rgb)
            mask = (sat_ch >= sat_min) & nonblack
            if bright_min > 0:
                mask = mask & (val_ch >= bright_min)
            # Fill ONLY small interior holes (threshold speckle), leaving large
            # between-branch gaps open so area = true tissue, not trapped water/paper.
            # A "hole" = background enclosed by tissue; fill it only if its area is
            # below --max-fill-hole-mm2 (converted to px via this frond's ppm).
            if args.max_fill_hole_mm2 > 0:
                filled = ndimage.binary_fill_holes(mask)
                holes = filled & (~mask)              # pixels that would be filled
                if holes.any():
                    hlbl, hn = ndimage.label(holes)
                    hsizes = ndimage.sum(np.ones_like(hlbl), hlbl, range(1, hn+1))
                    max_hole_px = args.max_fill_hole_mm2 * (ppm ** 2)
                    # re-fill only holes smaller than the threshold
                    keep = np.zeros_like(mask)
                    for hi in range(1, hn+1):
                        if hsizes[hi-1] <= max_hole_px:
                            keep |= (hlbl == hi)
                    mask = mask | keep
            # Bridge thin gaps from tape strips (morphological close: dilate then
            # erode). Only runs if --bridge-tape-mm > 0, so clean specimens are
            # untouched. Reconnects pieces the tape severed without much changing
            # the overall outline. Then keep ALL frond-sized components (not just
            # the single largest) so severed branches aren't discarded.
            if args.bridge_tape_mm > 0:
                r = max(1, int(round(args.bridge_tape_mm * ppm / 2.0)))
                struct = ndimage.generate_binary_structure(2, 1)
                mask = ndimage.binary_closing(mask, structure=struct, iterations=r)
                # keep components above a small size (drop specks, keep frond parts)
                clbl, cn = ndimage.label(mask)
                if cn > 1:
                    csizes = ndimage.sum(np.ones_like(clbl), clbl, range(1, cn+1))
                    biggest = csizes.max()
                    keepmask = np.zeros_like(mask)
                    for ci in range(1, cn+1):
                        # keep any component at least 5% of the largest (real frond
                        # pieces) — discards isolated speckle/label noise
                        if csizes[ci-1] >= 0.05 * biggest:
                            keepmask |= (clbl == ci)
                    mask = keepmask
            verts = np.loadtxt(mid_p, delimiter=",", ndmin=2)
            # load the branched-region start/end clicks if present
            br_p = first_existing(args.folder, stem, frond, "branched", "bushy")
            branched_pts = None
            if br_p and os.path.getsize(br_p) > 0:
                try:
                    branched_pts = np.loadtxt(br_p, delimiter=",", ndmin=2)
                except Exception:
                    branched_pts = None
            # load stipe line endpoints if present (for overlay + width)
            stipe_p = os.path.join(args.folder, f"{stem}_frond{frond}_stipe.txt")
            stipe_line = None
            stipe_w = -1.0
            if os.path.exists(stipe_p) and os.path.getsize(stipe_p) > 0:
                try:
                    sl = np.loadtxt(stipe_p, delimiter=",", ndmin=2)
                    if len(sl) >= 2 and np.isfinite(sl).all():
                        # use first and last point as the stipe endpoints
                        stipe_line = np.array([sl[0], sl[-1]])
                        stipe_px = float(np.hypot(stipe_line[1,0]-stipe_line[0,0],
                                                  stipe_line[1,1]-stipe_line[0,1]))
                        stipe_w = stipe_px / ppm
                except Exception:
                    stipe_line = None
                    stipe_w = -1.0
            max_gap_px = args.max_gap_mm * ppm
            keep_all = args.bridge_tape_mm > 0
            if args.overlay:
                res = measure_frond(mask, verts, ppm, max_gap_px,
                                    stipe_w_mm=stipe_w, branched_pts=branched_pts, want_seg=True,
                                    keep_all=keep_all, stipe_line=stipe_line)
                m, segdata = res if res else (None, None)
            else:
                m = measure_frond(mask, verts, ppm, max_gap_px,
                                  stipe_w_mm=stipe_w, branched_pts=branched_pts,
                                  keep_all=keep_all, stipe_line=stipe_line)
            if m is None:
                print(f"  EMPTY mask for {stem} frond {frond} — skipping")
                continue
            vals = [seq, filename, frond, round(ppm, 4)] + [m[c] for c in cols[4:]]
            out.write(",".join(fmt(v) for v in vals) + "\n")

            # sanity check: the reported max_width should equal the profile's own
            # peak. If it's well below, something is wrong in the width reporting.
            flag = ""
            try:
                if args.overlay and segdata and segdata[3]:
                    peak_px = max(segdata[3])
                    reported_px = m["max_width_mm"] * ppm
                    if reported_px < 0.95 * peak_px:
                        flag = "  <-- WARNING: reported max_width below profile peak (reporting bug)"
            except Exception:
                pass

            if args.overlay and segdata and segdata[2]:
                import matplotlib
                matplotlib.use("Agg")
                import matplotlib.pyplot as plt
                body, vv, seg, profile, bpts, bregion = segdata
                L = m['length_main_axis_mm']; br_len = m['branched_length_mm']
                br_frac = (br_len / L) if (L and np.isfinite(L) and np.isfinite(br_len)) else np.nan
                init_frac = (m['branch_start_mm'] / m['length_main_axis_mm']) if np.isfinite(m['branch_start_mm']) else np.nan
                br_sol = (m['branched_area_mm2'] / m['branched_hull_area_mm2']) if np.isfinite(m['branched_hull_area_mm2']) else np.nan
                (axp,ayp),(bx,by),(cx,cy) = seg
                fig, ax = plt.subplots(1, 3, figsize=(15, 7),
                                       gridspec_kw={"width_ratios":[3,3,2]})
                # ---- panel 0: full frond (color crop) with measured AREA shaded ----
                ax[0].imshow(rgb)
                # translucent cyan over the measured region (the largest component
                # = exactly the pixels counted for area_mm2). Lets you verify the
                # threshold captured the real thallus and nothing spurious.
                area_layer = np.zeros((*body.shape, 4), dtype=float)
                area_layer[body] = [0.1, 0.8, 0.9, 0.35]   # cyan, 35% opacity
                ax[0].imshow(area_layer)
                if bregion is not None and bregion.any():
                    ax[0].contour(bregion.astype(float), levels=[0.5], colors="orangered", linewidths=1.6)
                    ax[0].plot([], [], "-", color="orangered", lw=2,
                               label=f"branched region (solidity {br_sol:.3f})")
                ax[0].plot([], [], "s", color=(0.1,0.8,0.9), alpha=0.6,
                           label=f"measured area {m['area_mm2']:.1f} mm²")
                ax[0].plot(vv[:,0], vv[:,1], "c-o", ms=3, lw=1, label="main axis")
                ax[0].plot([axp,bx],[ayp,by], "r-", lw=3, label=f"max width {m['max_width_mm']:.2f} mm")
                ax[0].plot(cx,cy,"y*",ms=14)
                if bpts is not None and len(bpts) >= 1:
                    bp = np.atleast_2d(np.asarray(bpts, float))
                    for idx in range(len(bp)):
                        is_start = (idx % 2 == 0)
                        ax[0].plot(bp[idx,0], bp[idx,1], "o", ms=11,
                                   mfc=("lime" if is_start else "orange"), mec="black",
                                   label=("branched start" if (is_start and idx==0) else
                                          ("branched end" if (not is_start and idx==1) else None)))
                # stipe line on the full view (blue)
                if stipe_line is not None:
                    ax[0].plot(stipe_line[:,0], stipe_line[:,1], "b-", lw=2.5, label="stipe width")
                ax[0].legend(fontsize=8); ax[0].set_title(
                    f"{stem} frond {frond}  (branched fraction {br_frac:.2f}, branching starts at {init_frac:.2f} of length"
                    + (", axis traced tip-first" if m['main_axis_direction'] == "tip_first" else "") + ")"
                    + (f"\nFLAGGED: {m['qc_flags']}" if m['qc_flags'] else ""),
                    color=("red" if m['qc_flags'] else "black")); ax[0].axis("off")
                # ---- panel 1: width profile ----
                if profile:
                    ax[1].plot(profile, color="purple")
                    ax[1].axhline(max(profile), ls="--", color="r")
                    ax[1].set_title("crossing-width profile (px)")
                # ---- panel 2: zoomed stipe inset ----
                if stipe_line is not None:
                    sx_c = float(stipe_line[:,0].mean()); sy_c = float(stipe_line[:,1].mean())
                    span = float(np.hypot(*(stipe_line[1]-stipe_line[0])))
                    pad = max(span * 1.5, 25)
                    ax[2].imshow(rgb)
                    ax[2].plot(stipe_line[:,0], stipe_line[:,1], "b-", lw=3)
                    ax[2].plot(stipe_line[:,0], stipe_line[:,1], "bo", ms=6)
                    ax[2].set_xlim(sx_c - pad, sx_c + pad)
                    ax[2].set_ylim(sy_c + pad, sy_c - pad)   # inverted y for image coords
                    ax[2].set_title(f"stipe width = {m['stipe_width_mm']:.3f} mm")
                    ax[2].axis("off")
                else:
                    ax[2].text(0.5, 0.5, "no stipe line", ha="center", va="center")
                    ax[2].axis("off")
                ovp = os.path.join(args.overlay_dir or args.folder, f"{stem}_frond{frond}_overlay.png")
                os.makedirs(os.path.dirname(ovp), exist_ok=True)
                plt.tight_layout(); plt.savefig(ovp, dpi=80, bbox_inches="tight"); plt.close()

            print(f"  [{seq}] {stem} frond {frond}: "
                  f"area={m['area_mm2']:.2f} len={m['length_main_axis_mm']:.2f} "
                  f"maxW={m['max_width_mm']:.2f} medW={m['median_width_mm']:.2f} "
                  f"(n_comp={m['n_components']}){flag}")
    print("Wrote", out_path)

if __name__ == "__main__":
    main()
