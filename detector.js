/*
 * 조용한 카메라 · 문서 테두리 찾기 v2
 *
 * 여러 문서 스캐너의 방법을 섞었다.
 *  1) 윤곽선: 밝기 + 색(R-G, 노랑-파랑) 세 채널의 기울기 중 가장 센 것을 쓰고,
 *     비최대 억제 + 이중 문턱(Canny 방식)으로 가는 선만 남긴다.
 *     (OpenNoteScanner / jscanify 가 OpenCV Canny 로 하는 단계)
 *  2) 직선: 윤곽선 방향으로만 투표하는 허프 변환으로 곧은 선 후보를 뽑고,
 *     마주 보는 두 쌍을 골라 네모 후보를 만든다. (Dropbox 문서 인식의 선 → 네모 단계)
 *  3) 영역: 밝기 / '종이다움'(밝고 색이 없음)을 Otsu 로 가른 가장 큰 덩어리도 후보로 넣는다.
 *  4) 점수: 네 변이 실제 윤곽선 위에 놓였는지, 안팎 밝기 차이, 안쪽 여백이 고른지,
 *     각도, 크기, 직전 프레임과의 일치를 합쳐 가장 그럴듯한 네모를 고른다.
 *  5) 다듬기: 고른 네모의 각 변 근처 윤곽점을 소수점 단위로 찾아 직선을 다시 맞추고
 *     (가중 최소제곱 + 이상치 제거) 그 교점을 모서리로 쓴다. 찍을 때는 고해상도에서 한 번 더.
 */
(function (G) {
'use strict';
const PI = Math.PI, D2R = PI / 180;

/* ---------- 기본 도구 ---------- */
function polyArea(P){ let s = 0; for (let i = 0; i < P.length; i++){ const a = P[i], b = P[(i+1) % P.length]; s += a[0]*b[1] - b[0]*a[1] } return Math.abs(s) / 2 }
function orderQuad(q){
  const cx = (q[0][0]+q[1][0]+q[2][0]+q[3][0]) / 4, cy = (q[0][1]+q[1][1]+q[2][1]+q[3][1]) / 4;
  q = q.slice().sort((a, b) => Math.atan2(a[1]-cy, a[0]-cx) - Math.atan2(b[1]-cy, b[0]-cx));
  let s = 0; for (let i = 1; i < 4; i++) if (q[i][0] + q[i][1] < q[s][0] + q[s][1]) s = i;
  return q.slice(s).concat(q.slice(0, s));
}
function convex(q){
  let sg = 0;
  for (let i = 0; i < 4; i++){
    const a = q[i], b = q[(i+1) % 4], c = q[(i+2) % 4];
    const cr = (b[0]-a[0])*(c[1]-b[1]) - (b[1]-a[1])*(c[0]-b[0]);
    if (Math.abs(cr) < 1e-9) return false;
    const s = cr > 0 ? 1 : -1;
    if (!sg) sg = s; else if (s !== sg) return false;
  }
  return true;
}
function cornerAngles(q){
  const out = [];
  for (let i = 0; i < 4; i++){
    const p = q[(i+3) % 4], c = q[i], n = q[(i+1) % 4];
    const ax = p[0]-c[0], ay = p[1]-c[1], bx = n[0]-c[0], by = n[1]-c[1];
    const d = Math.hypot(ax, ay) * Math.hypot(bx, by) || 1;
    out.push(Math.acos(Math.max(-1, Math.min(1, (ax*bx + ay*by) / d))) / D2R);
  }
  return out;
}

/* ---------- 1) 전처리 + 기울기 ---------- */
function blur(src, w, h){
  const t = new Float32Array(w*h), o = new Float32Array(w*h);
  for (let y = 0; y < h; y++){
    const r = y*w;
    for (let x = 0; x < w; x++){
      const a = x > 1 ? x-2 : 0, b = x > 0 ? x-1 : 0, c = x < w-1 ? x+1 : w-1, d = x < w-2 ? x+2 : w-1;
      t[r+x] = (src[r+a] + 4*src[r+b] + 6*src[r+x] + 4*src[r+c] + src[r+d]) * .0625;
    }
  }
  for (let y = 0; y < h; y++){
    const a = (y > 1 ? y-2 : 0)*w, b = (y > 0 ? y-1 : 0)*w, c = (y < h-1 ? y+1 : h-1)*w, d = (y < h-2 ? y+2 : h-1)*w, r = y*w;
    for (let x = 0; x < w; x++) o[r+x] = (t[a+x] + 4*t[b+x] + 6*t[r+x] + 4*t[c+x] + t[d+x]) * .0625;
  }
  return o;
}
function sobelMax(a, w, h, k, gx, gy, mag){
  for (let y = 1; y < h-1; y++) for (let x = 1; x < w-1; x++){
    const i = y*w + x;
    const X = k * ((a[i-w+1] + 2*a[i+1] + a[i+w+1]) - (a[i-w-1] + 2*a[i-1] + a[i+w-1]));
    const Y = k * ((a[i+w-1] + 2*a[i+w] + a[i+w+1]) - (a[i-w-1] + 2*a[i-w] + a[i-w+1]));
    const m = Math.sqrt(X*X + Y*Y);
    if (m > mag[i]){ mag[i] = m; gx[i] = X; gy[i] = Y }
  }
}
function prepare(px, w, h){
  const n = w*h, L = new Float32Array(n), A = new Float32Array(n), B = new Float32Array(n);
  for (let i = 0, j = 0; i < n; i++, j += 4){
    const r = px[j], g = px[j+1], b = px[j+2];
    L[i] = .299*r + .587*g + .114*b; A[i] = r - g; B[i] = .5*(r + g) - b;
  }
  const Lb = blur(L, w, h), Ab = blur(A, w, h), Bb = blur(B, w, h);
  const gx = new Float32Array(n), gy = new Float32Array(n), mag = new Float32Array(n);
  sobelMax(Lb, w, h, 1, gx, gy, mag);
  sobelMax(Ab, w, h, .8, gx, gy, mag);
  sobelMax(Bb, w, h, .8, gx, gy, mag);
  return { w, h, n, L: Lb, A: Ab, B: Bb, gx, gy, mag, min: Math.min(w, h) };
}

/* ---------- 1b) Canny 방식 가는 윤곽선 ---------- */
function edges(S){
  const { w, h, n, gx, gy, mag } = S;
  // 문턱은 사진마다 다르게: 기울기 크기 분포의 상위 10%
  const hist = new Uint32Array(1024);
  for (let i = 0; i < n; i++) hist[Math.min(1023, mag[i] | 0)]++;
  let acc = 0, p90 = 0;
  for (let v = 0; v < 1024; v++){ acc += hist[v]; if (acc >= n * .9){ p90 = v; break } }
  const hi = Math.min(260, Math.max(45, p90 * 1.1)), lo = hi * .45;
  const E = new Uint8Array(n), st = new Int32Array(n);
  let sp = 0;
  for (let y = 1; y < h-1; y++) for (let x = 1; x < w-1; x++){
    const i = y*w + x, m = mag[i];
    if (m < lo) continue;
    const ax = Math.abs(gx[i]), ay = Math.abs(gy[i]);
    let a, b;
    if (ay <= .4142 * ax){ a = mag[i-1]; b = mag[i+1] }
    else if (ax <= .4142 * ay){ a = mag[i-w]; b = mag[i+w] }
    else if (gx[i] * gy[i] > 0){ a = mag[i-w-1]; b = mag[i+w+1] }
    else { a = mag[i-w+1]; b = mag[i+w-1] }
    if (m < a || m < b) continue;
    E[i] = 1;
    if (m >= hi){ E[i] = 2; st[sp++] = i }
  }
  while (sp){
    const i = st[--sp];
    for (let dy = -w; dy <= w; dy += w) for (let dx = -1; dx <= 1; dx++){
      const k = i + dy + dx;
      if (E[k] === 1){ E[k] = 2; st[sp++] = k }
    }
  }
  for (let i = 0; i < n; i++) E[i] = E[i] === 2 ? 1 : 0;
  S.E = E; S.hi = hi; S.lo = lo;
}

/* ---------- 2) 방향 투표 허프 변환 → 직선 ---------- */
const NT = 180, COS = new Float32Array(NT), SIN = new Float32Array(NT);
for (let t = 0; t < NT; t++){ COS[t] = Math.cos(t * D2R); SIN[t] = Math.sin(t * D2R) }
function angDiff(a, b){ let d = Math.abs(a - b) % PI; return d > PI/2 ? PI - d : d }
function hough(S, maxLines){
  const { w, h, E, gx, gy, mag, hi } = S, R = Math.ceil(Math.hypot(w, h)), NR = 2*R + 1;
  const acc = new Float32Array(NT * NR);
  for (let y = 1; y < h-1; y++) for (let x = 1; x < w-1; x++){
    const i = y*w + x;
    if (!E[i]) continue;
    let th = Math.atan2(gy[i], gx[i]); if (th < 0) th += PI;
    const t0 = Math.round(th / D2R), wt = Math.min(2, mag[i] / hi);
    for (let d = -4; d <= 4; d++){
      let t = t0 + d; if (t < 0) t += NT; else if (t >= NT) t -= NT;
      acc[t*NR + Math.round(x*COS[t] + y*SIN[t]) + R] += wt * (1 - Math.abs(d) * .08);
    }
  }
  const minV = Math.max(8, S.min * .07), peaks = [];
  for (let t = 0; t < NT; t++) for (let r = 2; r < NR-2; r++){
    const v = acc[t*NR + r];
    if (v < minV) continue;
    let ok = true;
    for (let dt = -2; dt <= 2 && ok; dt++){
      const tt = (t + dt + NT) % NT;
      for (let dr = -2; dr <= 2; dr++){ if ((dt || dr) && acc[tt*NR + r + dr] > v){ ok = false; break } }
    }
    if (ok) peaks.push([v, t, r - R]);
  }
  peaks.sort((a, b) => b[0] - a[0]);
  const cx = w/2, cy = h/2, out = [];
  for (const [v, t, r] of peaks){
    const th = t * D2R, rc = r - (cx*COS[t] + cy*SIN[t]);
    let dup = false;
    for (const L of out){
      if (angDiff(L.th, th) > 4 * D2R) continue;
      const flip = Math.abs(L.th - th) > PI/2;
      if (Math.abs(flip ? L.rc + rc : L.rc - rc) < S.min * .025){ dup = true; break }
    }
    if (!dup) out.push({ th, r, rc, v, c: COS[t], s: SIN[t] });
    if (out.length >= maxLines) break;
  }
  return out;
}
function meet(a, b){
  const det = a.c*b.s - a.s*b.c;
  if (Math.abs(det) < 1e-6) return null;
  return [(a.r*b.s - b.r*a.s) / det, (a.c*b.r - b.c*a.r) / det];
}
function lineQuads(S, lines){
  const { w, h } = S, mx = w * .08, my = h * .08, inside = p => p[0] > -mx && p[0] < w + mx && p[1] > -my && p[1] < h + my;
  const pairs = [];
  for (let i = 0; i < lines.length; i++) for (let j = i + 1; j < lines.length; j++){
    const a = lines[i], b = lines[j];
    if (angDiff(a.th, b.th) > 32 * D2R) continue;
    const flip = Math.abs(a.th - b.th) > PI/2;
    if (Math.abs(flip ? a.rc + b.rc : a.rc - b.rc) < S.min * .12) continue;
    const x = meet(a, b);
    if (x && x[0] > -w*.15 && x[0] < w*1.15 && x[1] > -h*.15 && x[1] < h*1.15) continue; // 화면 안에서 만나면 마주 보는 변이 아님
    let mt = flip ? (a.th + b.th + PI) / 2 : (a.th + b.th) / 2; if (mt >= PI) mt -= PI;
    pairs.push({ a, b, mt });
  }
  const quads = [];
  for (let p = 0; p < pairs.length; p++) for (let q = p + 1; q < pairs.length; q++){
    const P = pairs[p], Q = pairs[q];
    if (P.a === Q.a || P.a === Q.b || P.b === Q.a || P.b === Q.b) continue;
    if (angDiff(P.mt, Q.mt) < 35 * D2R) continue;
    const c1 = meet(P.a, Q.a), c2 = meet(Q.a, P.b), c3 = meet(P.b, Q.b), c4 = meet(Q.b, P.a);
    if (!c1 || !c2 || !c3 || !c4 || !inside(c1) || !inside(c2) || !inside(c3) || !inside(c4)) continue;
    const quad = orderQuad([c1, c2, c3, c4]);
    if (!convex(quad)) continue;
    const ar = polyArea(quad) / (w*h);
    if (ar < .05 || ar > 1.05) continue;
    quads.push(quad);
    if (quads.length > 6000) return quads;
  }
  return quads;
}

/* ---------- 3) 영역 후보 (Otsu + 가장 큰 덩어리) ---------- */
function hull(P){
  P = P.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  const cr = (o, a, b) => (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0]);
  const lo = [], up = [];
  for (const p of P){ while (lo.length > 1 && cr(lo[lo.length-2], lo[lo.length-1], p) <= 0) lo.pop(); lo.push(p) }
  for (let i = P.length - 1; i >= 0; i--){ const p = P[i]; while (up.length > 1 && cr(up[up.length-2], up[up.length-1], p) <= 0) up.pop(); up.push(p) }
  return lo.slice(0, -1).concat(up.slice(0, -1));
}
const tri = (a, b, c) => Math.abs((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])) / 2;
function maxQuad(P){
  const n = P.length; if (n < 4) return null;
  let best = 0, Q = null;
  for (let i = 0; i < n; i++) for (let k = i + 2; k < n; k++){
    if (i + n - k < 2) continue;
    let a1 = 0, j1 = -1, a2 = 0, j2 = -1;
    for (let j = i + 1; j < k; j++){ const t = tri(P[i], P[j], P[k]); if (t > a1){ a1 = t; j1 = j } }
    for (let j = k + 1; j < i + n; j++){ const t = tri(P[k], P[j % n], P[i]); if (t > a2){ a2 = t; j2 = j % n } }
    if (j1 > -1 && j2 > -1 && a1 + a2 > best){ best = a1 + a2; Q = [P[i], P[j1], P[k], P[j2]] }
  }
  return Q;
}
function regionQuad(v, w, h, book){
  const n = w*h, hist = new Float64Array(256);
  for (let i = 0; i < n; i++) hist[v[i]]++;
  let sum = 0; for (let k = 0; k < 256; k++) sum += k * hist[k];
  let sB = 0, wB = 0, best = -1, t = 128, gap = 0;
  for (let k = 0; k < 256; k++){
    wB += hist[k]; if (!wB) continue;
    const wF = n - wB; if (!wF) break;
    sB += k * hist[k];
    const mB = sB / wB, mF = (sum - sB) / wF, bv = wB * wF * (mB - mF) ** 2;
    if (bv > best){ best = bv; t = k; gap = mF - mB }
  }
  if (gap < 20) return null;
  const lab = new Int32Array(n), st = new Int32Array(n);
  let L = 0, bestL = 0, bestS = 0, secL = -1, secS = 0;
  for (let i = 0; i < n; i++){
    if (v[i] <= t || lab[i]) continue;
    L++; let sp = 0, s = 0; st[sp++] = i; lab[i] = L;
    while (sp){
      const k = st[--sp]; s++;
      const x = k % w;
      if (x > 0 && v[k-1] > t && !lab[k-1]){ lab[k-1] = L; st[sp++] = k-1 }
      if (x < w-1 && v[k+1] > t && !lab[k+1]){ lab[k+1] = L; st[sp++] = k+1 }
      if (k >= w && v[k-w] > t && !lab[k-w]){ lab[k-w] = L; st[sp++] = k-w }
      if (k < n-w && v[k+w] > t && !lab[k+w]){ lab[k+w] = L; st[sp++] = k+w }
    }
    if (s > bestS){ secS = bestS; secL = bestL; bestS = s; bestL = L }
    else if (s > secS){ secS = s; secL = L }
  }
  if (bestS < n * .05) return null;
  if (!book || secS < bestS * .35) secL = -1;
  const pts = [];
  for (let y = 0; y < h; y++){
    let l = -1, r = -1;
    for (let x = 0; x < w; x++){ const k = lab[y*w + x]; if (k === bestL || k === secL){ if (l < 0) l = x; r = x } }
    if (l > -1) pts.push([l, y], [r + 1, y], [l, y + 1], [r + 1, y + 1]);
  }
  let H = hull(pts);
  if (H.length > 64){ const s = H.length / 64; H = Array.from({ length: 64 }, (_, i) => H[Math.floor(i * s)]) }
  const q = maxQuad(H);
  if (!q || polyArea(q) / polyArea(H) < .8) return null;
  return orderQuad(q);
}

/* ---------- 4) 네모 점수 ---------- */
function inQuad(q, x, y, tol = 0){
  let sg = 0;
  for (let i = 0; i < 4; i++){
    const a = q[i], b = q[(i+1) % 4], len = Math.hypot(b[0]-a[0], b[1]-a[1]) || 1;
    const cr = ((b[0]-a[0])*(y-a[1]) - (b[1]-a[1])*(x-a[0])) / len;
    if (Math.abs(cr) <= tol) continue;
    const s = cr > 0 ? 1 : -1;
    if (!sg) sg = s; else if (s !== sg) return false;
  }
  return true;
}
function at(a, w, h, x, y){ x = x | 0; y = y | 0; return x < 0 || y < 0 || x >= w || y >= h ? NaN : a[y*w + x] }
// 빠른 1차 점수: 네 변이 윤곽선 위에 있는 비율 + 변마다 안팎 밝기 차이(가장 약한 변)
function quickEdge(q, S){
  const { w, h, gx, gy, L } = S, thr = S.lo, off = Math.max(2.5, S.min * .018);
  const cx = (q[0][0]+q[1][0]+q[2][0]+q[3][0]) / 4, cy = (q[0][1]+q[1][1]+q[2][1]+q[3][1]) / 4;
  let total = 0, worst = 1, cMin = 1e9;
  for (let k = 0; k < 4; k++){
    const a = q[k], b = q[(k+1) % 4], dx = b[0]-a[0], dy = b[1]-a[1], len = Math.hypot(dx, dy);
    if (len < S.min * .1) return { e: 0, m: 0, c: 0 };
    let nx = dy / len, ny = -dx / len;
    if (((a[0]+b[0])/2 - cx)*nx + ((a[1]+b[1])/2 - cy)*ny < 0){ nx = -nx; ny = -ny }
    const m = Math.max(8, Math.min(40, len / 3 | 0));
    let hit = 0, sIn = 0, sOut = 0, sN = 0;
    for (let s = 0; s < m; s++){
      const t = .08 + .84 * (s + .5) / m, px = a[0] + dx*t, py = a[1] + dy*t;
      for (let o = -1.5; o <= 1.5; o += 1.5){
        const x = px + nx*o + .5 | 0, y = py + ny*o + .5 | 0;
        if (x < 0 || y < 0 || x >= w || y >= h) continue;
        const i = y*w + x;
        if (Math.abs(gx[i]*nx + gy[i]*ny) > thr){ hit++; break }
      }
      const li = at(L, w, h, px - nx*off, py - ny*off), lo2 = at(L, w, h, px + nx*off, py + ny*off);
      if (li === li && lo2 === lo2){ sIn += li; sOut += lo2; sN++ }
    }
    const f = hit / m; total += f; if (f < worst) worst = f;
    const c = sN ? Math.abs(sIn - sOut) / sN : 0; if (c < cMin) cMin = c;
  }
  return { e: total / 4, m: worst, c: Math.min(1, cMin / 22) };
}
function score(q, S, opt){
  const { w, h, gx, gy, L } = S, thr = S.lo;
  const ang = cornerAngles(q);
  if (ang.some(a => a < 45 || a > 135)) return null;
  const area = polyArea(q) / (w*h);
  const cx = (q[0][0]+q[1][0]+q[2][0]+q[3][0]) / 4, cy = (q[0][1]+q[1][1]+q[2][1]+q[3][1]) / 4;
  const off = Math.max(2.5, S.min * .018);
  let eSum = 0, eMin = 1, inS = 0, inQ = 0, outS = 0, nIO = 0, consSum = 0, brightSides = 0, cMin = 1e9, cSum = 0, inMin = 1e9, chS = 0, pSum = 0;
  const off2 = off * 2.2;
  if (!S.ref) S.ref = brightRef(S.L);
  for (let k = 0; k < 4; k++){
    const a = q[k], b = q[(k+1) % 4], dx = b[0]-a[0], dy = b[1]-a[1], len = Math.hypot(dx, dy);
    let nx = dy / len, ny = -dx / len;
    if (((a[0]+b[0])/2 - cx)*nx + ((a[1]+b[1])/2 - cy)*ny < 0){ nx = -nx; ny = -ny }
    const m = Math.max(10, Math.min(80, len / 1.5 | 0));
    let hit = 0, cnt = 0, pos = 0, neg = 0, sIn = 0, sOut = 0, sN = 0, pp = 0, pN = 0;
    for (let s = 0; s < m; s++){
      const t = .06 + .88 * (s + .5) / m, px = a[0] + dx*t, py = a[1] + dy*t;
      cnt++;
      let best = 0;
      for (let o = -2; o <= 2; o++){
        const x = px + nx*o + .5 | 0, y = py + ny*o + .5 | 0;
        if (x < 0 || y < 0 || x >= w || y >= h) continue;
        const i = y*w + x, v = Math.abs(gx[i]*nx + gy[i]*ny);
        if (v > best) best = v;
      }
      if (best > thr) hit++;
      const li = at(L, w, h, px - nx*off, py - ny*off), lo2 = at(L, w, h, px + nx*off, py + ny*off);
      if (li === li && lo2 === lo2){
        inS += li; inQ += li*li; outS += lo2; nIO++;
        sIn += li; sOut += lo2; sN++;
        // 종이다움: 테두리 바로 안쪽(여백)의 색 진하기
        const ia = at(S.A, w, h, px - nx*off2, py - ny*off2), ib = at(S.B, w, h, px - nx*off2, py - ny*off2), l2 = at(L, w, h, px - nx*off2, py - ny*off2);
        if (ia === ia){
          const ch = Math.sqrt(ia*ia + ib*ib); chS += ch; pN++;
          // 흰색의 55% 이상 밝고 색이 거의 없으면 '종이 점' (그림자 진 종이 포함, 손·매트 제외)
          if (l2 >= S.ref * .55 && ch < 24) pp++;
        }
        if (li > lo2 + 4) pos++; else if (li < lo2 - 4) neg++;
      }
    }
    // 변마다 안팎 밝기 차이: 종이 안의 표 선은 양쪽이 다 종이라 차이가 작음
    const sc = sN ? Math.abs(sIn - sOut) / sN : 0;
    cSum += sc; if (sc < cMin) cMin = sc;
    if (sN){ const im = sIn / sN; if (im < inMin) inMin = im }
    // 변의 70% 이상이 종이 점이면 그 변은 종이 (손이 일부 가려도 괜찮음)
    pSum += pN ? Math.min(1, pp / pN / .7) : 0;
    const f = hit / cnt;
    eSum += f; if (f < eMin) eMin = f;
    consSum += (Math.max(pos, neg) + 1) / (pos + neg + 2);
    if (pos > neg) brightSides++;
  }
  const edge = eSum / 4;
  if (!nIO) return null;
  const inM = inS / nIO, outM = outS / nIO, inStd = Math.sqrt(Math.max(0, inQ / nIO - inM*inM));
  const contrast = .4 * Math.min(1, cSum / 4 / 35) + .6 * Math.min(1, cMin / 22);
  const bright = inM > outM ? 1 : .55;
  const unif = 1 - Math.min(1, inStd / 28);
  const shape = 1 - ang.reduce((s, a) => s + Math.abs(a - 90), 0) / 4 / 45;
  const cons = consSum / 4;
  // 종이다움: 가장 어두운 변의 안쪽 여백도 사진 속 밝은 쪽만큼 하얗고, 색이 없어야 함
  // (종이 밑에 깔린 어두운 매트·책상·노트 테두리를 걸러냄)
  const chroma = chS / Math.max(1, nIO);
  // 그림자 진 종이(흰색의 60%쯤)도 종이로 인정, 어두운 매트(30% 이하)는 아님
  const paper = pSum / 4;
  let total = edge * .34 + eMin * .12 + contrast * bright * .16 + cons * .07 + unif * .08 + shape * .04
            + paper * .16 + Math.sqrt(Math.min(1, area)) * (opt.book ? .2 : .08) + (brightSides === 4 ? .04 : 0);
  if (opt.prevPx){
    const dg = Math.hypot(w, h);
    const md = q.reduce((s, p, i) => s + Math.hypot(p[0] - opt.prevPx[i][0], p[1] - opt.prevPx[i][1]), 0) / 4 / dg;
    if (md < .04) total += .07 * (1 - md / .04);
  }
  return { q, total, edge, eMin, contrast, unif, area, cMin, paper, inMin, inM, outM, brightSides, chroma };
}

/* ---------- 5) 변 다듬기 (소수점 위치 + 가중 직선 맞춤) ---------- */
function bil(a, w, h, x, y){
  if (x < 0 || y < 0 || x > w - 1.001 || y > h - 1.001) return 0;
  const ix = x | 0, iy = y | 0, fx = x - ix, fy = y - iy, i = iy*w + ix;
  return a[i]*(1-fx)*(1-fy) + a[i+1]*fx*(1-fy) + a[i+w]*(1-fx)*fy + a[i+w+1]*fx*fy;
}
function fitLine(pts){
  // 가중 전체 최소제곱 (주성분 방향)
  let W = 0, mx = 0, my = 0;
  for (const p of pts){ W += p[2]; mx += p[0]*p[2]; my += p[1]*p[2] }
  if (!W) return null;
  mx /= W; my /= W;
  let sxx = 0, sxy = 0, syy = 0;
  for (const p of pts){ const dx = p[0]-mx, dy = p[1]-my; sxx += p[2]*dx*dx; sxy += p[2]*dx*dy; syy += p[2]*dy*dy }
  const th = .5 * Math.atan2(2*sxy, sxx - syy), c = Math.cos(th), s = Math.sin(th);
  // 법선 (−s, c)
  return { c: -s, s: c, r: -s*mx + c*my };
}
function refineQuad(q, S, band){
  const { w, h, gx, gy } = S, thr = S.lo * .8;
  const cx = (q[0][0]+q[1][0]+q[2][0]+q[3][0]) / 4, cy = (q[0][1]+q[1][1]+q[2][1]+q[3][1]) / 4;
  const lines = [];
  for (let k = 0; k < 4; k++){
    const a = q[k], b = q[(k+1) % 4], dx = b[0]-a[0], dy = b[1]-a[1], len = Math.hypot(dx, dy);
    let nx = dy / len, ny = -dx / len;
    if (((a[0]+b[0])/2 - cx)*nx + ((a[1]+b[1])/2 - cy)*ny < 0){ nx = -nx; ny = -ny }
    const m = Math.max(12, Math.min(400, len | 0)), pts = [];
    for (let s = 0; s < m; s++){
      const t = .05 + .9 * (s + .5) / m, px = a[0] + dx*t, py = a[1] + dy*t;
      let best = 0, bo = 0;
      const vals = [];
      for (let o = -band; o <= band; o++){
        const x = px + nx*o, y = py + ny*o;
        const v = Math.abs(bil(gx, w, h, x, y)*nx + bil(gy, w, h, x, y)*ny);
        vals.push(v);
        if (v > best){ best = v; bo = o }
      }
      if (best < thr) continue;
      const j = bo + band, v0 = vals[j-1], v1 = vals[j], v2 = vals[j+1];
      let sub = bo;
      if (v0 !== undefined && v2 !== undefined){ const d = v0 - 2*v1 + v2; if (d < 0) sub += .5 * (v0 - v2) / d }
      pts.push([px + nx*sub, py + ny*sub, best]);
    }
    let L = pts.length >= 8 ? fitLine(pts) : null;
    // 이상치 빼고 한 번 더
    if (L){
      const keep = pts.filter(p => Math.abs(L.c*p[0] + L.s*p[1] - L.r) < Math.max(1, band * .35));
      L = keep.length >= 8 ? fitLine(keep) : L;
    }
    // 윤곽점이 모자라면 원래 변 그대로 (법선 n, 점 a를 지남)
    lines.push(!L || pts.length < m * .25 ? { c: nx, s: ny, r: nx*a[0] + ny*a[1] } : L);
  }
  const out = [];
  for (let k = 0; k < 4; k++){
    const p = meet(lines[(k+3) % 4], lines[k]);
    if (!p || Math.hypot(p[0] - q[k][0], p[1] - q[k][1]) > band * 2.5) out.push(q[k].slice());
    else out.push(p);
  }
  return convex(out) ? out : q;
}

/* ---------- 바깥에서 쓰는 함수 ---------- */
function toGray(L){ const g = new Uint8Array(L.length); for (let i = 0; i < L.length; i++) g[i] = L[i]; return g }
function brightRef(L){
  // 사진에서 밝은 쪽(상위 8%) 밝기: 종이가 보통 여기에 해당
  const hst = new Uint32Array(256);
  for (let i = 0; i < L.length; i += 3) hst[Math.max(0, Math.min(255, L[i] | 0))]++;
  let need = (L.length / 3) * .08, v = 255;
  for (; v > 0; v--){ need -= hst[v]; if (need <= 0) break }
  return Math.max(60, v);
}
function detect(px, w, h, opt = {}){
  const S = prepare(px, w, h);
  S.ref = brightRef(S.L);
  edges(S);
  const lines = hough(S, 30);
  let cands = lineQuads(S, lines);
  // 영역 후보 두 가지: 밝기, 종이다움(밝고 색 없음)
  const g = toGray(S.L), paper = new Uint8Array(S.n);
  for (let i = 0; i < S.n; i++){ const ch = Math.sqrt(S.A[i]*S.A[i] + S.B[i]*S.B[i]); paper[i] = Math.max(0, Math.min(255, S.L[i] - ch * 1.2)) }
  const extra = [regionQuad(g, w, h, opt.book), regionQuad(paper, w, h, opt.book)].filter(Boolean);
  const prevPx = opt.prev ? opt.prev.map(([x, y]) => [x * w, y * h]) : null;
  if (prevPx) extra.push(prevPx);
  // 1차: 윤곽선 비율 + 안팎 차이로 추리고, 거의 같은 네모는 하나만 남겨서 상위만 자세히
  const quick = cands.map(q => ({ q, k: quickEdge(q, S) })).filter(c => c.k.m > .2 && c.k.e > .35);
  const qv = c => c.k.e + c.k.m + c.k.c * 1.2;
  quick.sort((a, b) => qv(b) - qv(a));
  const near = S.min * .02, pool = [];
  for (const c of quick){
    if (pool.some(p => p.every((pt, i) => Math.abs(pt[0] - c.q[i][0]) < near && Math.abs(pt[1] - c.q[i][1]) < near))) continue;
    pool.push(c.q);
    if (pool.length >= 90) break;
  }
  pool.push(...extra);
  const sopt = { book: !!opt.book, prevPx };
  const scored = [];
  for (const q of pool){ const s = score(q, S, sopt); if (s && s.contrast >= .15) scored.push(s) }
  scored.sort((a, b) => b.total - a.total);
  let best = scored[0] || null;
  // 점수가 비슷하면 바깥 테두리(더 크고 지금 것을 감싸는 네모)를 고름: 종이 안의 표·그림 상자 대신 종이 전체
  if (best){
    const top = best.total;
    for (let pass = 0; pass < 3; pass++){
      const inner = best;
      // 바깥 후보는 안쪽 여백이 종이처럼 밝아야 함 (어두운 매트·책상 테두리는 제외)
      const cx = inner.q.reduce((s, p) => s + p[0], 0) / 4, cy = inner.q.reduce((s, p) => s + p[1], 0) / 4;
      const outer = scored.filter(s => s !== inner && s.area > inner.area * 1.2 && s.total >= top - .12 &&
        s.eMin >= .4 && s.edge >= .6 && s.contrast >= Math.max(.25, inner.contrast * .6) && s.cMin >= inner.cMin * .85 && s.paper >= Math.max(.6, Math.min(.85, inner.paper - .15)) && inQuad(s.q, cx, cy) && inner.q.filter(p => inQuad(s.q, p[0], p[1], 3)).length >= 3);
      if (!outer.length) break;
      best = outer.reduce((a, b) => b.total > a.total ? b : a);
    }
  }
  let q = null;
  if (best && best.edge >= .45 && best.eMin >= .22 && best.total >= .5 && best.area >= (opt.minArea || .1)){
    q = refineQuad(best.q, S, Math.max(2, Math.round(S.min * .012)));
    q = orderQuad(q);
  }
  return {
    q: q ? q.map(([x, y]) => [x / w, y / h]) : null,
    score: best ? best.total : 0, best, gray: g, w, h,
    debug: { lines: lines.length, cands: cands.length, pool: pool.length }
  };
}
// 찍은 뒤 고해상도에서 모서리 한 번 더 다듬기
function refine(px, w, h, qn){
  const S = prepare(px, w, h);
  edges(S);
  const q = qn.map(([x, y]) => [x * w, y * h]);
  const r = orderQuad(refineQuad(q, S, Math.max(3, Math.round(Math.min(w, h) * .01))));
  return r.map(([x, y]) => [x / w, y / h]);
}

G.Detector = { detect, refine, polyArea, orderQuad, version: 2, _t: { prepare, edges, hough, lineQuads, quickEdge, score } };
})(typeof window !== 'undefined' ? window : globalThis);
