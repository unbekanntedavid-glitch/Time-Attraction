"""Field-aware numerical comparison used by the --check-tol modes of this package.

Policy (introduced after the reproducibility review of the gate package, 2026-12-13):
  * observables (every number whose JSON path or CSV column does not contain 'resid'):
        strict relative tolerance TOL_REL = 1e-9, NaN-safe, signs must agree, exact zeros must stay zero;
  * residual fields (path segment or column name containing 'resid'):
        these are normalised numerical residuals (e.g. the white-dwarf virial residual (3P + Omega)/(-Omega),
        the neutron-star Tolman residual (I_eps + 3 I_p - M)/M); their reference scale is the physical
        virial / mass scale they are normalised by, so a purely relative test is meaningless near zero.
        They are compared with an absolute tolerance TOL_RES_ABS = 1e-9 (in units of that physical scale)
        and must in addition stay below RES_VALID = 1e-8 in magnitude (the residual must remain a residual);
  * PNG figures: byte identity is tested by --check; --check-tol decodes both images and requires the same
        pixel shape, mean absolute pixel difference <= PNG_MEAN (on a 0..1 scale) and at most PNG_FRAC of the
        pixels differing by more than 0.1, and identical PNG text metadata.  This detects changed content
        (curves, labels, legends moved or missing) but tolerates font-rasteriser differences between
        environments; it cannot certify that two visually similar plots carry identical numbers.
"""
import csv, json, math, re, struct, zlib

TOL_REL = 1e-9
TOL_RES_ABS = 1e-9
RES_VALID = 1e-8
PNG_MEAN = 0.01
PNG_FRAC = 0.02
RES_PAT = re.compile(r"resid", re.IGNORECASE)


def is_residual(path):
    return any(RES_PAT.search(str(p)) for p in path)


def num_close(a, b, rel=TOL_REL):
    """Relative test for observables: NaN==NaN, inf==inf, signs agree, |a-b| <= rel*max(|a|,|b|)."""
    if a != a or b != b:
        return (a != a) and (b != b)
    if math.isinf(a) or math.isinf(b):
        return a == b
    if a == 0.0 or b == 0.0:
        return a == b
    if (a > 0) != (b > 0):
        return False
    return abs(a - b) <= rel * max(abs(a), abs(b))


def res_close(a, b, tol=TOL_RES_ABS, valid=RES_VALID):
    """Absolute test for normalised residuals."""
    if a != a or b != b:
        return (a != a) and (b != b)
    if math.isinf(a) or math.isinf(b):
        return False
    return abs(a - b) <= tol and abs(a) <= valid and abs(b) <= valid


def _walk(a, b, path, bad, rel):
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            bad.append((path, "keys differ"))
            return
        for k in sorted(a):
            _walk(a[k], b[k], path + [k], bad, rel)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            bad.append((path, "length differs"))
            return
        for i, (x, y) in enumerate(zip(a, b)):
            _walk(x, y, path + [i], bad, rel)
    elif isinstance(a, bool) or isinstance(b, bool):
        if a is not b:
            bad.append((path, "%r vs %r" % (a, b)))
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        fa, fb = float(a), float(b)
        ok = res_close(fa, fb) if is_residual(path) else num_close(fa, fb, rel)
        if not ok:
            bad.append((path, "%r vs %r" % (a, b)))
    elif a is None or b is None:
        if a is not b:
            bad.append((path, "%r vs %r" % (a, b)))
    elif a != b:
        bad.append((path, "%r vs %r" % (a, b)))


def compare_obj(a, b, rel=TOL_REL):
    bad = []
    _walk(a, b, [], bad, rel)
    return bad


def _cell(s):
    try:
        return float(s)
    except ValueError:
        return None


def compare_csv(fa, fb, rel=TOL_REL):
    ra = list(csv.reader(open(fa, encoding="utf-8")))
    rb = list(csv.reader(open(fb, encoding="utf-8")))
    if len(ra) != len(rb) or not ra or ra[0] != rb[0]:
        return [(["shape"], "rows/header differ")]
    bad = []
    for i, (x, y) in enumerate(zip(ra[1:], rb[1:])):
        if len(x) != len(y):
            bad.append(([i], "row length differs"))
            continue
        for h, u, v in zip(ra[0], x, y):
            fu, fv = _cell(u), _cell(v)
            if fu is None or fv is None:
                if u != v:
                    bad.append(([i, h], "%r vs %r" % (u, v)))
            else:
                ok = res_close(fu, fv) if is_residual([h]) else num_close(fu, fv, rel)
                if not ok:
                    bad.append(([i, h], "%r vs %r" % (u, v)))
    return bad


def compare_file(fa, fb, rel=TOL_REL):
    if fa.endswith(".json"):
        return compare_obj(json.load(open(fa, encoding="utf-8")), json.load(open(fb, encoding="utf-8")), rel)
    if fa.endswith(".csv"):
        return compare_csv(fa, fb, rel)
    if fa.endswith(".png"):
        return compare_png(fa, fb)
    return [] if open(fa, "rb").read() == open(fb, "rb").read() else [(["bytes"], "text differs")]


def png_text(path):
    """tEXt chunks of a PNG as a dict (pure python)."""
    data = open(path, "rb").read()
    assert data[:8] == b"\x89PNG\r\n\x1a\n", "not a PNG: " + path
    pos, out = 8, {}
    while pos < len(data):
        n = struct.unpack(">I", data[pos:pos + 4])[0]
        typ = data[pos + 4:pos + 8]
        body = data[pos + 8:pos + 8 + n]
        if typ == b"tEXt":
            k, _, v = body.partition(b"\x00")
            out[k.decode("latin-1")] = v.decode("latin-1")
        elif typ == b"zTXt":
            k, _, v = body.partition(b"\x00")
            out[k.decode("latin-1")] = zlib.decompress(v[1:]).decode("latin-1")
        elif typ == b"iTXt":
            k, _, rest = body.partition(b"\x00")
            out[k.decode("latin-1")] = rest.decode("utf-8", "replace")
        pos += 12 + n
    return out


def compare_png(fa, fb, mean_tol=PNG_MEAN, frac_tol=PNG_FRAC):
    import numpy as np
    import matplotlib.image as mpimg
    bad = []
    if png_text(fa) != png_text(fb):
        bad.append((["png-metadata"], "text chunks differ"))
    A, B = mpimg.imread(fa), mpimg.imread(fb)
    if A.shape != B.shape:
        return bad + [(["png-shape"], "%r vs %r" % (A.shape, B.shape))]
    D = np.abs(A.astype(float) - B.astype(float))
    m = float(D.mean())
    f = float((D.max(axis=-1) > 0.1).mean()) if D.ndim == 3 else float((D > 0.1).mean())
    if m > mean_tol or f > frac_tol:
        bad.append((["png-pixels"], "mean %.4g, frac %.4g" % (m, f)))
    return bad
