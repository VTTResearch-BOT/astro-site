/* fitscut.js - Viscous Time Astro
   Cuts a window out of a large FITS image inside the browser, reading only the
   header and the rows it needs. Output is byte-for-byte what cutout_fits_1024.py
   writes: a single-HDU 32-bit float FITS file with the sky coordinates (WCS) kept.
   The pixel values are copied unchanged (or only converted to 32-bit float when
   the source is stored as integers with BSCALE/BZERO). */
(function (root) {
  'use strict';
  var BLOCK = 2880;

  function err(msg) { var e = new Error(msg); e.fitscut = true; return e; }
  async function bytes(file, a, b) { return new Uint8Array(await file.slice(a, b).arrayBuffer()); }
  function ascii(u8) { var s = ''; for (var i = 0; i < u8.length; i++) s += String.fromCharCode(u8[i]); return s; }

  /* ---------------------------------------------------------- header values
     Values keep their FITS type: {t:'s'|'i'|'f'|'b', v}. Same rules as the script. */
  function parseValue(raw) {
    raw = raw.trim();
    if (raw.charAt(0) === "'") {
      var end = raw.indexOf("'", 1);
      while (end !== -1 && raw.charAt(end + 1) === "'") end = raw.indexOf("'", end + 2);
      if (end === -1) end = raw.length;
      return {t: 's', v: raw.slice(1, end).replace(/''/g, "'").replace(/\s+$/, '')};
    }
    var v = raw.split('/')[0].trim();
    if (v === 'T') return {t: 'b', v: true};
    if (v === 'F') return {t: 'b', v: false};
    if (/^[+-]?\d+$/.test(v)) return {t: 'i', v: parseInt(v, 10)};
    var f = v.replace(/D/g, 'E');
    if (/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(f) || /^[+-]?(inf|nan)$/i.test(f)) return {t: 'f', v: parseFloat(f)};
    return {t: 's', v: v};
  }
  function num(h, k, d) { var x = h[k]; return x && (x.t === 'i' || x.t === 'f') ? x.v : d; }
  function str(h, k) { var x = h[k]; return x ? String(x.v) : ''; }

  async function readHeader(file, pos) {
    var hdr = {}, ncards = 0;
    for (var b = 0; b < 2000; b++) {
      if (pos + (b + 1) * BLOCK > file.size) return null;
      var blk = ascii(await bytes(file, pos + b * BLOCK, pos + (b + 1) * BLOCK));
      for (var i = 0; i < BLOCK; i += 80) {
        var card = blk.substr(i, 80), key = card.slice(0, 8).trim();
        ncards++;
        if (key === 'END') return {h: hdr, start: pos + (b + 1) * BLOCK};
        if (card.slice(8, 10) === '= ' && !(key in hdr)) hdr[key] = parseValue(card.slice(10));
      }
    }
    return null;
  }
  function dataBytes(h) {
    var naxis = num(h, 'NAXIS', 0), n = 0;
    if (naxis > 0) { n = 1; for (var i = 1; i <= naxis; i++) n *= num(h, 'NAXIS' + i, 0); }
    n = Math.floor(Math.abs(num(h, 'BITPIX', 8)) / 8) * num(h, 'GCOUNT', 1) * (num(h, 'PCOUNT', 0) + n);
    return Math.ceil(n / BLOCK) * BLOCK;
  }

  /* ---------------------------------------------------------- inspect a file */
  async function inspect(file) {
    if (file.size < BLOCK) throw err('This file is too small to be a FITS image.');
    var head = await bytes(file, 0, 6);
    if (head[0] === 0x1f && head[1] === 0x8b) throw err('This file is compressed (.gz). Please decompress it first (on Windows with 7-Zip, on a Mac by double-clicking it), then choose the .fits file.');
    if (ascii(head) !== 'SIMPLE') throw err('This does not look like a FITS file. Please choose a .fits file, not a JPEG, PNG or TIFF image.');
    var hdus = [], primary = null, pos = 0, idx = 0;
    while (pos < file.size && idx < 200) {
      var r = await readHeader(file, pos);
      if (!r) break;
      var h = r.h;
      if (idx === 0) primary = h;
      if (h.ZIMAGE && h.ZIMAGE.v === true) throw err('This file is tile-compressed (.fz). Please decompress it first (for example with funpack), then choose the .fits file.');
      var naxis = num(h, 'NAXIS', 0);
      var isImg = idx === 0 || ['IMAGE', 'IUEIMAGE'].indexOf(str(h, 'XTENSION').trim()) >= 0;
      var flat = true; for (var k = 3; k <= naxis; k++) if (num(h, 'NAXIS' + k, 1) !== 1) flat = false;
      if (isImg && naxis >= 2 && num(h, 'NAXIS1', 0) > 1 && num(h, 'NAXIS2', 0) > 1 && flat) hdus.push({idx: idx, h: h, start: r.start});
      pos = r.start + dataBytes(h); idx++;
    }
    var pick = null;
    ['SCI', 'SCIENCE'].forEach(function (kind) { if (!pick) hdus.forEach(function (it) { if (!pick && str(it.h, 'EXTNAME').trim().toUpperCase() === kind) pick = it; }); });
    if (!pick && hdus.length) pick = hdus.reduce(function (a, b) { return num(b.h, 'NAXIS1') * num(b.h, 'NAXIS2') > num(a.h, 'NAXIS1') * num(a.h, 'NAXIS2') ? b : a; });
    if (!pick) return {ok: false, primary: primary || {}};
    var bp = num(pick.h, 'BITPIX');
    if ([8, 16, 32, 64, -32, -64].indexOf(bp) < 0) throw err('Unsupported pixel format (BITPIX = ' + bp + ').');
    var filt = '';
    ['FILTER', 'FILTER1', 'FILTER2'].some(function (k) {
      var v = (pick.h[k] ? str(pick.h, k) : str(primary || {}, k)).trim();
      if (v && ['CLEAR1L', 'CLEAR2L', 'CLEAR'].indexOf(v) < 0) { filt = v; return true; } return false; });
    return {ok: true, name: file.name, h: pick.h, primary: primary || {}, idx: pick.idx, start: pick.start,
            nx: num(pick.h, 'NAXIS1'), ny: num(pick.h, 'NAXIS2'), bitpix: bp, filter: filt,
            bscale: num(pick.h, 'BSCALE', 1.0), bzero: num(pick.h, 'BZERO', 0.0)};
  }

  /* ---------------------------------------------------------- minimal TAN WCS */
  var D2R = Math.PI / 180;
  function TanWCS(h) {
    var c1 = str(h, 'CTYPE1');
    if (!(/TAN$/.test(c1) || /TAN-SIP$/.test(c1)) || !h.CRVAL1) throw err('no TAN WCS');
    this.crpix = [num(h, 'CRPIX1'), num(h, 'CRPIX2')];
    this.crval = [num(h, 'CRVAL1') * D2R, num(h, 'CRVAL2') * D2R];
    var cd;
    if (h.CD1_1) cd = [[num(h, 'CD1_1', 0), num(h, 'CD1_2', 0)], [num(h, 'CD2_1', 0), num(h, 'CD2_2', 0)]];
    else if (h.CDELT1) {
      var d1 = num(h, 'CDELT1'), d2 = num(h, 'CDELT2');
      var pc = [[num(h, 'PC1_1', 1), num(h, 'PC1_2', 0)], [num(h, 'PC2_1', 0), num(h, 'PC2_2', 1)]];
      if (h.CROTA2 && !h.PC1_1) { var r = num(h, 'CROTA2') * D2R; pc = [[Math.cos(r), -Math.sin(r) * d2 / d1], [Math.sin(r) * d1 / d2, Math.cos(r)]]; }
      cd = [[d1 * pc[0][0], d1 * pc[0][1]], [d2 * pc[1][0], d2 * pc[1][1]]];
    } else throw err('no CD/CDELT');
    if ([this.crpix[0], this.crpix[1], this.crval[0], this.crval[1]].some(function (v) { return typeof v !== 'number' || !isFinite(v); })) throw err('bad WCS');
    this.cd = cd;
    var det = cd[0][0] * cd[1][1] - cd[0][1] * cd[1][0];
    if (!det) throw err('singular WCS');
    this.icd = [[cd[1][1] / det, -cd[0][1] / det], [-cd[1][0] / det, cd[0][0] / det]];
    this.scale = Math.sqrt(Math.abs(det)) * 3600;
  }
  TanWCS.prototype.pix2sky = function (x, y) {
    var dx = x - this.crpix[0], dy = y - this.crpix[1];
    var u = (this.cd[0][0] * dx + this.cd[0][1] * dy) * D2R, v = (this.cd[1][0] * dx + this.cd[1][1] * dy) * D2R;
    var a0 = this.crval[0], d0 = this.crval[1], den = Math.cos(d0) - v * Math.sin(d0);
    return [a0 + Math.atan2(u, den), Math.atan2(Math.sin(d0) + v * Math.cos(d0), Math.hypot(u, den))];
  };
  TanWCS.prototype.sky2pix = function (a, d) {
    var a0 = this.crval[0], d0 = this.crval[1];
    var cosc = Math.sin(d0) * Math.sin(d) + Math.cos(d0) * Math.cos(d) * Math.cos(a - a0);
    var u = Math.cos(d) * Math.sin(a - a0) / cosc;
    var v = (Math.cos(d0) * Math.sin(d) - Math.sin(d0) * Math.cos(d) * Math.cos(a - a0)) / cosc;
    u /= D2R; v /= D2R;
    return [this.icd[0][0] * u + this.icd[0][1] * v + this.crpix[0], this.icd[1][0] * u + this.icd[1][1] * v + this.crpix[1]];
  };

  /* ---------------------------------------------------------- header writing */
  function fmtG16(x) {            // Python '%.16G'
    if (x === 0) return (1 / x < 0) ? '-0' : '0';
    if (!isFinite(x)) return isNaN(x) ? 'NAN' : (x > 0 ? 'INF' : '-INF');
    var e = parseInt(x.toExponential(15).split('e')[1], 10);
    if (e < -4 || e >= 16) {
      var p = x.toExponential(15).split('e'), m = p[0];
      if (m.indexOf('.') >= 0) m = m.replace(/0+$/, '').replace(/\.$/, '');
      var ex = parseInt(p[1], 10);
      return m + 'E' + (ex < 0 ? '-' : '+') + (Math.abs(ex) < 10 ? '0' : '') + Math.abs(ex);
    }
    var s = x.toFixed(15 - e);
    if (s.indexOf('.') >= 0) s = s.replace(/0+$/, '').replace(/\.$/, '');
    return s;
  }
  function rjust(s, n) { while (s.length < n) s = ' ' + s; return s; }
  function ljust(s, n) { while (s.length < n) s += ' '; return s; }
  function card(key, val, comment) {
    var v;
    if (val.t === 'b') v = rjust(val.v ? 'T' : 'F', 20);
    else if (val.t === 'i') v = rjust(String(val.v), 20);
    else if (val.t === 'f') {
      var s = fmtG16(val.v), i = s.indexOf('E'), m = i >= 0 ? s.slice(0, i) : s, e = i >= 0 ? s.slice(i + 1) : '';
      if (m.indexOf('.') < 0) m += '.0';
      v = rjust(m + (e ? 'E' + e : ''), 20);
    } else v = ljust("'" + ljust(String(val.v).replace(/'/g, "''"), 8) + "'", 20);
    var c = ljust(key, 8) + '= ' + v;
    if (comment) c += ' / ' + comment;
    return ljust(c.slice(0, 80), 80);
  }
  var B = function (v) { return {t: 'b', v: v}; }, I = function (v) { return {t: 'i', v: v}; },
      F = function (v) { return {t: 'f', v: v}; }, S = function (v) { return {t: 's', v: v}; };
  function buildHeader(info, x0, y0, size) {
    var h = info.h, prim = info.primary;
    var get = function (k) { return k in h ? h[k] : prim[k]; };
    var cards = [card('SIMPLE', B(true), 'conforms to FITS standard'), card('BITPIX', I(-32), '32-bit IEEE float'),
                 card('NAXIS', I(2)), card('NAXIS1', I(size)), card('NAXIS2', I(size))];
    ['TELESCOP', 'INSTRUME', 'DETECTOR', 'FILTER', 'FILTER1', 'FILTER2', 'BUNIT', 'PHOTFLAM', 'PHOTPLAM', 'PHOTZPT', 'EXPTIME'].forEach(function (k) {
      var v = get(k); if (v && v.v !== '') cards.push(card(k, v)); });
    ['CTYPE1', 'CTYPE2', 'CRVAL1', 'CRVAL2', 'CD1_1', 'CD1_2', 'CD2_1', 'CD2_2', 'CDELT1', 'CDELT2', 'PC1_1', 'PC1_2', 'PC2_1', 'PC2_2', 'RADESYS', 'EQUINOX'].forEach(function (k) {
      var v = h[k]; if (!v) return;
      if (k === 'CTYPE1' || k === 'CTYPE2') v = S(String(v.v).replace(/-SIP/g, ''));
      cards.push(card(k, v)); });
    if (h.CRPIX1) { cards.push(card('CRPIX1', F(Number(h.CRPIX1.v) - x0))); cards.push(card('CRPIX2', F(Number(h.CRPIX2.v) - y0))); }
    cards.push(card('CUT_X0', I(x0), '0-based first column in source'));
    cards.push(card('CUT_Y0', I(y0), '0-based first row in source'));
    cards.push(card('CUT_HDU', I(info.idx), 'source HDU number'));
    cards.push(card('CUT_SRC', S(String(info.name).replace(/^.*[\\\/]/, '').slice(0, 60))));
    cards = cards.slice(0, 35); cards.push(ljust('END', 80));
    var s = cards.join(''); while (s.length % BLOCK) s += ' ';
    var out = new Uint8Array(s.length); for (var i = 0; i < s.length; i++) out[i] = s.charCodeAt(i) & 0xff;
    return out;
  }

  /* ---------------------------------------------------------- the cut */
  function defaultBox(info, size) { return [Math.floor((info.nx - size) / 2), Math.floor((info.ny - size) / 2)]; }
  function cutoutWCS(info, x0, y0) {          // WCS of a cutout made at (x0, y0)
    var h = Object.assign({}, info.h);
    if (h.CRPIX1) { h.CRPIX1 = F(Number(h.CRPIX1.v) - x0); h.CRPIX2 = F(Number(h.CRPIX2.v) - y0); }
    return new TanWCS(h);
  }
  /* Box in file B centred on the same sky point as the centre of the window
     (x0, y0, wA x hA) of file A. When A is uploaded uncut, pass 0, 0 and its full size. */
  function matchBox(infoA, x0, y0, infoB, size, wA, hA) {
    wA = wA || size; hA = hA || size;
    try {
      var wa = cutoutWCS(infoA, x0, y0), wb = new TanWCS(infoB.h);
      var sky = wa.pix2sky((wA + 1) / 2, (hA + 1) / 2), p = wb.sky2pix(sky[0], sky[1]);
      return {x0: pyRound(p[0] - (size + 1) / 2), y0: pyRound(p[1] - (size + 1) / 2), wcs: true,
              scaleOk: Math.abs(wb.scale / wa.scale - 1) <= 0.01};
    } catch (e) {
      if (infoA.nx === infoB.nx && infoA.ny === infoB.ny) return {x0: x0, y0: y0, wcs: false, scaleOk: true};
      var d = defaultBox(infoB, size); return {x0: d[0], y0: d[1], wcs: false, scaleOk: true};
    }
  }
  function pyRound(v) { var f = Math.floor(v), d = v - f; return d > 0.5 ? f + 1 : d < 0.5 ? f : (f % 2 === 0 ? f : f + 1); }

  async function cut(file, info, x0, y0, size, onProgress) {
    size = size || 1024;
    if (x0 < 0 || y0 < 0 || x0 + size > info.nx || y0 + size > info.ny)
      throw err('The ' + size + ' × ' + size + ' window falls outside this ' + info.nx + ' × ' + info.ny + ' image. Choose another position.');
    var bp = info.bitpix, bpp = Math.abs(bp) / 8, rowB = info.nx * bpp;
    var head = buildHeader(info, x0, y0, size);
    var dataLen = size * size * 4, pad = (BLOCK - dataLen % BLOCK) % BLOCK;
    var out = new Uint8Array(head.length + dataLen + pad);
    out.set(head, 0);
    var dv = new DataView(out.buffer), o = head.length, raw = bp === -32 && info.bscale === 1 && info.bzero === 0;
    var empty = 0, CH = Math.max(1, Math.min(size, Math.floor(16e6 / rowB)));
    for (var r0 = y0; r0 < y0 + size; r0 += CH) {
      var n = Math.min(CH, y0 + size - r0);
      var chunk = await bytes(file, info.start + r0 * rowB, info.start + (r0 + n) * rowB);
      if (chunk.length < n * rowB) throw err('The file ends early; it may be incomplete. Please download it again.');
      var cv = new DataView(chunk.buffer, chunk.byteOffset, chunk.byteLength);
      for (var r = 0; r < n; r++) {
        var base = r * rowB + x0 * bpp;
        if (raw) { out.set(chunk.subarray(base, base + size * 4), o); o += size * 4; }
        else for (var c = 0; c < size; c++) {
          var p = base + c * bpp, v;
          switch (bp) {
            case 8: v = cv.getUint8(p); break; case 16: v = cv.getInt16(p); break; case 32: v = cv.getInt32(p); break;
            case 64: v = Number(cv.getBigInt64(p)); break; case -64: v = cv.getFloat64(p); break; default: v = cv.getFloat32(p);
          }
          if (info.bscale !== 1 || info.bzero !== 0) v = v * info.bscale + info.bzero;
          dv.setFloat32(o, v); o += 4;
        }
      }
      if (onProgress) onProgress((r0 + n - y0) / size);
    }
    for (var q = head.length; q < head.length + dataLen; q += 4) { var f = dv.getFloat32(q); if (f === 0 || f !== f) empty++; }
    var stem = String(info.name).replace(/^.*[\\\/]/, '').replace(/\.(fits|fit|fts)$/i, '');
    return {blob: new Blob([out], {type: 'application/fits'}), bytes: out, empty: empty / (size * size),
            name: stem + '_cut' + size + '.fits', x0: x0, y0: y0};
  }

  /* ---------------------------------------------------------- preview */
  async function preview(file, info, maxW) {
    maxW = maxW || 360;
    var s = Math.max(1, Math.ceil(Math.max(info.nx, info.ny) / maxW));
    var w = Math.ceil(info.nx / s), hgt = Math.ceil(info.ny / s), bpp = Math.abs(info.bitpix) / 8, rowB = info.nx * bpp;
    var vals = new Float32Array(w * hgt);
    for (var j = 0; j < hgt; j++) {
      var row = await bytes(file, info.start + j * s * rowB, info.start + j * s * rowB + rowB);
      var dv = new DataView(row.buffer, row.byteOffset, row.byteLength);
      for (var i = 0; i < w; i++) {
        var p = i * s * bpp, v;
        if (p + bpp > row.length) { v = NaN; }
        else switch (info.bitpix) {
          case 8: v = dv.getUint8(p); break; case 16: v = dv.getInt16(p); break; case 32: v = dv.getInt32(p); break;
          case 64: v = Number(dv.getBigInt64(p)); break; case -64: v = dv.getFloat64(p); break; default: v = dv.getFloat32(p);
        }
        vals[j * w + i] = v * info.bscale + info.bzero;
      }
    }
    var fin = []; for (var k = 0; k < vals.length; k += 3) if (isFinite(vals[k]) && vals[k] !== 0) fin.push(vals[k]);
    fin.sort(function (a, b) { return a - b; });
    var lo = fin.length ? fin[Math.floor(fin.length * 0.25)] : 0, hi = fin.length ? fin[Math.floor(fin.length * 0.995)] : 1;
    var sc = (hi - lo) || 1, img = new Uint8ClampedArray(w * hgt * 4);
    for (var y = 0; y < hgt; y++) for (var x = 0; x < w; x++) {
      var t = (vals[y * w + x] - lo) / sc, g = isFinite(t) ? Math.round(255 * Math.asinh(Math.max(0, t) * 10) / Math.asinh(10)) : 0;
      var q = ((hgt - 1 - y) * w + x) * 4;      // FITS row 0 is at the bottom
      img[q] = img[q + 1] = img[q + 2] = Math.min(255, g); img[q + 3] = 255;
    }
    return {w: w, h: hgt, step: s, rgba: img};
  }

  root.FitsCut = {inspect: inspect, cut: cut, preview: preview, defaultBox: defaultBox, matchBox: matchBox,
                  _fmtG16: fmtG16, _pyRound: pyRound};
})(typeof window !== 'undefined' ? window : globalThis);
