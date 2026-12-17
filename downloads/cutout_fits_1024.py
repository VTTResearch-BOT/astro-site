#!/usr/bin/env python3
"""
cutout_fits_1024.py  -  Viscous Time Research Team

Cuts a 1024 x 1024 piece out of a large FITS image (e.g. a 580 MB HST/JWST
mosaic) without loading the whole file into memory, and writes it as a
single-HDU 32-bit float FITS file of exactly 4,199,040 bytes, ready to upload
to Viscous Time Astro (https://astro.vtt-tech.com).

Needs only Python 3. NumPy is optional and is used only for the final
alignment check (--ref).

Usage (on Windows type  py  instead of  python3)
  python3 cutout_fits_1024.py BIG.fits [OUT.fits] [--ref FIRST_CUTOUT.fits]
                              [--x0 N --y0 N] [--size 1024]

  BIG.fits   the large mosaic (.fits or .fits.gz)
  OUT.fits   output name; if left out it is named from the FILTER keyword,
             e.g. cutout_F606W_1024.fits
  --ref      a cutout you already made from another filter. If both files carry
             sky coordinates (WCS), the new cutout is centred on exactly the
             same point of sky. Without --ref, or without WCS, the central
             1024 x 1024 of the mosaic is taken.
  --offset-x / --offset-y   extra shift in pixels, only if the check asks
             for it.
  --verify-ref FILE  same as --ref, kept for compatibility with the earlier
             instructions.
"""
import argparse, gzip, math, os, struct, sys

BLOCK = 2880


# ---------------------------------------------------------------- reading
def open_any(path):
    with open(path, 'rb') as f:
        magic = f.read(2)
    if magic == b'\x1f\x8b':
        return gzip.open(path, 'rb')
    return open(path, 'rb')


def parse_value(raw):
    raw = raw.strip()
    if raw.startswith("'"):
        end = raw.find("'", 1)
        while end != -1 and raw[end + 1:end + 2] == "'":
            end = raw.find("'", end + 2)
        return raw[1:end].replace("''", "'").rstrip()
    v = raw.split('/', 1)[0].strip()
    if v == 'T':
        return True
    if v == 'F':
        return False
    try:
        return int(v)
    except ValueError:
        try:
            return float(v.replace('D', 'E'))
        except ValueError:
            return v


def read_header(f):
    """Returns (dict, list of raw cards) or (None, None) at end of file."""
    hdr, cards = {}, []
    while True:
        blk = f.read(BLOCK)
        if len(blk) < BLOCK:
            return (None, None) if not cards else (hdr, cards)
        for i in range(0, BLOCK, 80):
            card = blk[i:i + 80].decode('ascii', 'replace')
            key = card[:8].strip()
            cards.append(card)
            if key == 'END':
                return hdr, cards
            if card[8:10] == '= ' and key not in hdr:
                hdr[key] = parse_value(card[10:])


def data_bytes(h):
    naxis = h.get('NAXIS', 0)
    if naxis == 0:
        n = 0
    else:
        n = 1
        for i in range(1, naxis + 1):
            n *= h.get('NAXIS%d' % i, 0)
    n = abs(h.get('BITPIX', 8)) // 8 * h.get('GCOUNT', 1) * (h.get('PCOUNT', 0) + n)
    return (n + BLOCK - 1) // BLOCK * BLOCK


def find_image_hdus(path):
    """List every HDU that holds a 2-D image: (index, header, data offset)."""
    out, primary = [], None
    with open_any(path) as f:
        pos, idx = 0, 0
        while True:
            f.seek(pos)
            h, cards = read_header(f)
            if h is None:
                break
            if idx == 0:
                primary = h
            start = f.tell()
            naxis = h.get('NAXIS', 0)
            is_img = idx == 0 or h.get('XTENSION', '').strip() in ('IMAGE', 'IUEIMAGE')
            if h.get('ZIMAGE') is True:
                raise SystemExit('This file is tile-compressed (.fz). Please decompress it first '
                                 '(funpack, or astropy) and run again.')
            if is_img and naxis >= 2 and h.get('NAXIS1', 0) > 1 and h.get('NAXIS2', 0) > 1 \
                    and all(h.get('NAXIS%d' % k, 1) == 1 for k in range(3, naxis + 1)):
                out.append((idx, h, start))
            pos = start + data_bytes(h)
            idx += 1
    return out, primary or {}


def pick_hdu(hdus):
    if not hdus:
        raise SystemExit('No 2-D image found in this file.')
    for kind in ('SCI', 'SCIENCE'):
        for item in hdus:
            if str(item[1].get('EXTNAME', '')).strip().upper() == kind:
                return item
    return max(hdus, key=lambda it: it[1]['NAXIS1'] * it[1]['NAXIS2'])


# ---------------------------------------------------------------- WCS (TAN)
class TanWCS:
    """Minimal gnomonic (TAN) WCS, enough to line two mosaics up."""

    def __init__(self, h):
        c1, c2 = str(h.get('CTYPE1', '')), str(h.get('CTYPE2', ''))
        if not (c1.endswith('TAN') or c1.endswith('TAN-SIP')) or 'CRVAL1' not in h:
            raise ValueError('no TAN WCS')
        self.crpix = (float(h['CRPIX1']), float(h['CRPIX2']))
        self.crval = (math.radians(float(h['CRVAL1'])), math.radians(float(h['CRVAL2'])))
        if 'CD1_1' in h:
            cd = [[h.get('CD1_1', 0.0), h.get('CD1_2', 0.0)],
                  [h.get('CD2_1', 0.0), h.get('CD2_2', 0.0)]]
        elif 'CDELT1' in h:
            d1, d2 = float(h['CDELT1']), float(h['CDELT2'])
            pc = [[h.get('PC1_1', 1.0), h.get('PC1_2', 0.0)],
                  [h.get('PC2_1', 0.0), h.get('PC2_2', 1.0)]]
            if 'CROTA2' in h and 'PC1_1' not in h:
                r = math.radians(float(h['CROTA2']))
                pc = [[math.cos(r), -math.sin(r) * d2 / d1], [math.sin(r) * d1 / d2, math.cos(r)]]
            cd = [[d1 * pc[0][0], d1 * pc[0][1]], [d2 * pc[1][0], d2 * pc[1][1]]]
        else:
            raise ValueError('no CD/CDELT')
        self.cd = [[float(v) for v in row] for row in cd]
        det = self.cd[0][0] * self.cd[1][1] - self.cd[0][1] * self.cd[1][0]
        self.icd = [[self.cd[1][1] / det, -self.cd[0][1] / det],
                    [-self.cd[1][0] / det, self.cd[0][0] / det]]
        self.scale = math.sqrt(abs(det)) * 3600.0  # arcsec / pixel

    def pix2sky(self, x, y):  # 1-based pixels -> radians
        dx, dy = x - self.crpix[0], y - self.crpix[1]
        u = math.radians(self.cd[0][0] * dx + self.cd[0][1] * dy)
        v = math.radians(self.cd[1][0] * dx + self.cd[1][1] * dy)
        a0, d0 = self.crval
        den = math.cos(d0) - v * math.sin(d0)
        a = a0 + math.atan2(u, den)
        d = math.atan2(math.sin(d0) + v * math.cos(d0), math.hypot(u, den))
        return a, d

    def sky2pix(self, a, d):
        a0, d0 = self.crval
        cosc = math.sin(d0) * math.sin(d) + math.cos(d0) * math.cos(d) * math.cos(a - a0)
        u = math.cos(d) * math.sin(a - a0) / cosc
        v = (math.cos(d0) * math.sin(d) - math.sin(d0) * math.cos(d) * math.cos(a - a0)) / cosc
        u, v = math.degrees(u), math.degrees(v)
        dx = self.icd[0][0] * u + self.icd[0][1] * v
        dy = self.icd[1][0] * u + self.icd[1][1] * v
        return dx + self.crpix[0], dy + self.crpix[1]


# ---------------------------------------------------------------- writing
def card(key, value, comment=''):
    if isinstance(value, bool):
        v = '%20s' % ('T' if value else 'F')
    elif isinstance(value, int):
        v = '%20d' % value
    elif isinstance(value, float):
        s = '%.16G' % value
        m, _, e = s.partition('E')
        if '.' not in m:
            m += '.0'
        v = '%20s' % (m + ('E' + e if e else ''))
    else:
        s = "'%-8s'" % str(value).replace("'", "''")
        v = '%-20s' % s
    c = '%-8s= %s' % (key, v)
    if comment:
        c += ' / ' + comment
    return c[:80].ljust(80)


def build_header(h, primary, x0, y0, size, src_name, hdu_idx):
    get = lambda k: h.get(k, primary.get(k))
    cards = [card('SIMPLE', True, 'conforms to FITS standard'),
             card('BITPIX', -32, '32-bit IEEE float'),
             card('NAXIS', 2),
             card('NAXIS1', size),
             card('NAXIS2', size)]
    for k in ('TELESCOP', 'INSTRUME', 'DETECTOR', 'FILTER', 'FILTER1', 'FILTER2', 'BUNIT',
              'PHOTFLAM', 'PHOTPLAM', 'PHOTZPT', 'EXPTIME'):
        v = get(k)
        if v not in (None, ''):
            cards.append(card(k, v))
    for k in ('CTYPE1', 'CTYPE2', 'CRVAL1', 'CRVAL2', 'CD1_1', 'CD1_2', 'CD2_1', 'CD2_2',
              'CDELT1', 'CDELT2', 'PC1_1', 'PC1_2', 'PC2_1', 'PC2_2', 'RADESYS', 'EQUINOX'):
        v = h.get(k)
        if v is not None:
            if k in ('CTYPE1', 'CTYPE2'):
                v = str(v).replace('-SIP', '')
            cards.append(card(k, v))
    if 'CRPIX1' in h:
        cards.append(card('CRPIX1', float(h['CRPIX1']) - x0))
        cards.append(card('CRPIX2', float(h['CRPIX2']) - y0))
    cards.append(card('CUT_X0', x0, '0-based first column in source'))
    cards.append(card('CUT_Y0', y0, '0-based first row in source'))
    cards.append(card('CUT_HDU', hdu_idx, 'source HDU number'))
    cards.append(card('CUT_SRC', os.path.basename(src_name)[:60]))
    cards = cards[:35]  # keep the header to one 2880-byte block
    cards.append('END'.ljust(80))
    raw = ''.join(cards).encode('ascii')
    return raw + b' ' * ((-len(raw)) % BLOCK)


def convert_row(raw, bitpix, bscale, bzero, n):
    if bitpix == -32 and bscale == 1.0 and bzero == 0.0:
        return raw
    fmt = {8: 'B', 16: 'h', 32: 'i', 64: 'q', -32: 'f', -64: 'd'}[bitpix]
    vals = struct.unpack('>%d%s' % (n, fmt), raw)
    if bscale != 1.0 or bzero != 0.0:
        vals = [v * bscale + bzero for v in vals]
    return struct.pack('>%df' % n, *vals)


# ---------------------------------------------------------------- check
def verify(out_path, ref_path):
    try:
        import numpy as np
    except ImportError:
        print('\n[check] NumPy is not installed, so the alignment check was skipped.')
        print('        To install it, then run again:')
        print('          Windows:        py -m pip install numpy')
        print('          macOS:          python3 -m pip install numpy')
        print('          Ubuntu/Debian:  sudo apt install -y python3-numpy')
        return

    def load(p):
        with open_any(p) as f:
            hdus, _ = find_image_hdus(p)
            _, h, start = pick_hdu(hdus)
            f.seek(start)
            bp = h['BITPIX']
            n = h['NAXIS1'] * h['NAXIS2']
            dt = {8: '>u1', 16: '>i2', 32: '>i4', 64: '>i8', -32: '>f4', -64: '>f8'}[bp]
            a = np.frombuffer(f.read(n * abs(bp) // 8), dtype=dt).astype(np.float64)
            a = a * h.get('BSCALE', 1.0) + h.get('BZERO', 0.0)
            return a.reshape(h['NAXIS2'], h['NAXIS1'])

    a, b = load(ref_path), load(out_path)
    if a.shape != b.shape:
        print('\n[check] Sizes differ (%s vs %s); check skipped.' % (a.shape, b.shape))
        return

    def prep(x):
        x = np.where(np.isfinite(x), x, 0.0)
        med = np.median(x)
        mad = np.median(np.abs(x - med)) * 1.4826 or 1.0
        x = np.clip((x - med) / mad, -5, 50)  # tame bright stars / cosmic rays
        w = np.outer(np.hanning(x.shape[0]), np.hanning(x.shape[1]))
        return (x - x.mean()) * w

    A, B = np.fft.fft2(prep(a)), np.fft.fft2(prep(b))
    R = A * np.conj(B)
    R /= np.abs(R) + 1e-12
    c = np.fft.ifft2(R).real
    iy, ix = np.unravel_index(np.argmax(c), c.shape)
    ny, nx = c.shape
    dy = iy if iy <= ny // 2 else iy - ny
    dx = ix if ix <= nx // 2 else ix - nx
    peak = c.max() / (c.std() + 1e-12)
    za, zb = ~np.isfinite(a) | (a == 0), ~np.isfinite(b) | (b == 0)
    union = (za | zb).sum()
    empty = union > 0.01 * a.size
    iou = (za & zb).sum() / union if empty else None
    print('\n[check] Alignment against %s' % os.path.basename(ref_path))
    print('        Phase-correlation shift: (dx=%+d px, dy=%+d px), peak strength %.1f sigma'
          % (dx, dy, peak))
    if iou is None:
        print('        Empty-border overlap (IoU): no empty border in either cutout')
    else:
        print('        Empty-border overlap (IoU): %.3f' % iou)
    if dx == 0 and dy == 0 and peak > 8:
        print('        STATUS: PIXEL-EXACT CO-REGISTRATION CONFIRMED')
    elif peak <= 8:
        print('        STATUS: correlation too weak to judge; compare the two cutouts by eye before uploading.')
    else:
        print('        STATUS: SHIFTED. Run again adding:  --offset-x %d --offset-y %d'
              % (-dx, -dy))


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description='1024x1024 streaming FITS cutout')
    ap.add_argument('input')
    ap.add_argument('output', nargs='?')
    ap.add_argument('--ref')
    ap.add_argument('--verify-ref')
    ap.add_argument('--offset-x', type=int, default=0)
    ap.add_argument('--offset-y', type=int, default=0)
    ap.add_argument('--size', type=int, default=1024)
    ap.add_argument('--x0', type=int, help='absolute 0-based first column (overrides centring)')
    ap.add_argument('--y0', type=int, help='absolute 0-based first row (overrides centring)')
    args = ap.parse_args()
    ref = args.ref or args.verify_ref
    size = args.size

    print('Reading the layout of %s (%.0f MB) ...' % (args.input, os.path.getsize(args.input) / 1e6))
    hdus, primary = find_image_hdus(args.input)
    idx, h, start = pick_hdu(hdus)
    nx, ny, bp = h['NAXIS1'], h['NAXIS2'], h['BITPIX']
    filt = next((str(h.get(k, primary.get(k, ''))).strip() for k in ('FILTER', 'FILTER1', 'FILTER2')
                 if str(h.get(k, primary.get(k, ''))).strip() not in ('', 'CLEAR1L', 'CLEAR2L', 'CLEAR')), '')
    print('Found 2D image in HDU #%d  EXTNAME=%s  %d x %d px  BITPIX=%d  FILTER=%s'
          % (idx, str(h.get('EXTNAME', '-')).strip() or '-', nx, ny, bp, filt or '-'))

    # where to cut
    how = 'central %dx%d crop' % (size, size)
    x0, y0 = (nx - size) // 2, (ny - size) // 2
    if ref:
        rh_list, rprim = find_image_hdus(ref)
        _, rh, _ = pick_hdu(rh_list)
        try:
            w_in, w_ref = TanWCS(h), TanWCS(rh)
            c = (rh['NAXIS1'] + 1) / 2.0, (rh['NAXIS2'] + 1) / 2.0
            ra, dec = w_ref.pix2sky(*c)
            px, py = w_in.sky2pix(ra, dec)
            x0 = int(round(px - (size + 1) / 2.0))
            y0 = int(round(py - (size + 1) / 2.0))
            how = 'centred on the sky position of %s (RA %.6f, Dec %.6f)' % (
                os.path.basename(ref), math.degrees(ra) % 360, math.degrees(dec))
            if abs(w_in.scale / w_ref.scale - 1) > 0.01:
                print('WARNING: pixel scale differs (%.4f" vs %.4f" per px); the two cutouts will '
                      'not match pixel for pixel.' % (w_in.scale, w_ref.scale))
            frac = (px - (size + 1) / 2.0 - x0, py - (size + 1) / 2.0 - y0)
            print('Sub-pixel residual after rounding: (%.2f, %.2f) px' % frac)
        except (ValueError, KeyError, ZeroDivisionError):
            print('Note: no usable sky coordinates in one of the files; using the central crop.')
    if args.x0 is not None or args.y0 is not None:
        x0 = args.x0 if args.x0 is not None else x0
        y0 = args.y0 if args.y0 is not None else y0
        how = 'absolute box (x0, y0) = (%d, %d)' % (x0, y0)
    x0 += args.offset_x
    y0 += args.offset_y
    if x0 < 0 or y0 < 0 or x0 + size > nx or y0 + size > ny:
        raise SystemExit('The %dx%d box at x0=%d, y0=%d falls outside this %dx%d image.'
                         % (size, size, x0, y0, nx, ny))
    print('Cutting %s: columns %d-%d, rows %d-%d' % (how, x0, x0 + size - 1, y0, y0 + size - 1))

    out = args.output or ('cutout_%s_1024.fits' % (filt.upper() if filt else 'image'))
    if os.path.abspath(out) == os.path.abspath(args.input):
        raise SystemExit('Output name is the same as the input; choose another name.')
    bscale, bzero = float(h.get('BSCALE', 1.0)), float(h.get('BZERO', 0.0))
    bpp = abs(bp) // 8
    with open_any(args.input) as f, open(out, 'wb') as g:
        g.write(build_header(h, primary, x0, y0, size, args.input, idx))
        for r in range(y0, y0 + size):
            f.seek(start + (r * nx + x0) * bpp)
            raw = f.read(size * bpp)
            g.write(convert_row(raw, bp, bscale, bzero, size))
        g.write(b'\0' * ((-size * size * 4) % BLOCK))
    n = os.path.getsize(out)
    print('Done! Created %s (%s bytes = %.2f MB)' % (out, format(n, ','), n / 2**20))
    with open(out, 'rb') as g:
        g.seek(BLOCK)
        vals = struct.unpack('>%df' % (size * size), g.read(size * size * 4))
    empty = sum(1 for v in vals if v == 0.0 or v != v)
    print('Empty (zero or NaN) pixels in the cutout: %.1f%%' % (100.0 * empty / len(vals)))
    if empty > 0.2 * len(vals):
        print('WARNING: a large part of this cutout has no data. Choose another window with --x0 and --y0.')

    if ref:
        verify(out, ref)


if __name__ == '__main__':
    main()
