// 예전(v1) 문서 찾기: 밝은 덩어리 방식. 비교용으로만 씀
(function(G){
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
function orderQuad(q){
  const cx = q.reduce((s, p) => s + p[0], 0) / 4, cy = q.reduce((s, p) => s + p[1], 0) / 4;
  q = q.slice().sort((a, b) => Math.atan2(a[1]-cy, a[0]-cx) - Math.atan2(b[1]-cy, b[0]-cx));
  let s = 0; for (let i = 1; i < 4; i++) if (q[i][0] + q[i][1] < q[s][0] + q[s][1]) s = i;
  return q.slice(s).concat(q.slice(0, s));
}
function findQuad(px, w, h, book){
  const n = w * h, g = new Uint8Array(n), b = new Uint8Array(n);
  for (let i = 0, j = 0; i < n; i++, j += 4) g[i] = (px[j]*77 + px[j+1]*150 + px[j+2]*29) >> 8;
  for (let y = 0; y < h; y++) for (let x = 0; x < w; x++){
    let s = 0, c = 0;
    for (let j = -1; j <= 1; j++) for (let i = -1; i <= 1; i++){
      const xx = x + i, yy = y + j;
      if (xx >= 0 && yy >= 0 && xx < w && yy < h){ s += g[yy*w + xx]; c++ }
    }
    b[y*w + x] = s / c;
  }
  // 밝은 종이 / 어두운 바탕을 가르는 기준값 (Otsu)
  const hist = new Float64Array(256); for (let i = 0; i < n; i++) hist[b[i]]++;
  let sum = 0; for (let v = 0; v < 256; v++) sum += v * hist[v];
  let sB = 0, wB = 0, best = -1, t = 128, gap = 0;
  for (let v = 0; v < 256; v++){
    wB += hist[v]; if (!wB) continue;
    const wF = n - wB; if (!wF) break;
    sB += v * hist[v];
    const mB = sB / wB, mF = (sum - sB) / wF, bv = wB * wF * (mB - mF) ** 2;
    if (bv > best){ best = bv; t = v; gap = mF - mB }
  }
  if (gap < 30) return { q: null, gray: b, w, h };
  // 가장 큰 밝은 덩어리
  const lab = new Int32Array(n), st = new Int32Array(n);
  let L = 0, bestL = 0, bestS = 0, secL = -1, secS = 0;
  for (let i = 0; i < n; i++){
    if (b[i] <= t || lab[i]) continue;
    L++; let sp = 0, s = 0; st[sp++] = i; lab[i] = L;
    while (sp){
      const k = st[--sp]; s++;
      const x = k % w;
      if (x > 0 && b[k-1] > t && !lab[k-1]){ lab[k-1] = L; st[sp++] = k-1 }
      if (x < w-1 && b[k+1] > t && !lab[k+1]){ lab[k+1] = L; st[sp++] = k+1 }
      if (k >= w && b[k-w] > t && !lab[k-w]){ lab[k-w] = L; st[sp++] = k-w }
      if (k < n-w && b[k+w] > t && !lab[k+w]){ lab[k+w] = L; st[sp++] = k+w }
    }
    if (s > bestS){ secS = bestS; secL = bestL; bestS = s; bestL = L }
    else if (s > secS){ secS = s; secL = L }
  }
  if (bestS < n * .08) return { q: null, gray: b, w, h };
  // 펼친 책: 가운데 그림자 때문에 두 쪽이 따로 잡히면 합침
  if (!book || secS < bestS * .35) secL = -1;
  const pts = [];
  for (let y = 0; y < h; y++){
    let l = -1, r = -1;
    for (let x = 0; x < w; x++){ const k = lab[y*w + x]; if (k === bestL || k === secL){ if (l < 0) l = x; r = x } }
    if (l > -1){ pts.push([l, y], [r + 1, y], [l, y + 1], [r + 1, y + 1]) }
  }
  let H = hull(pts);
  if (H.length > 72){ const s = H.length / 72; H = Array.from({ length: 72 }, (_, i) => H[Math.floor(i * s)]) }
  let q = maxQuad(H);
  if (!q) return { q: null, gray: b, w, h };
  const qa = polyArea(q), ha = polyArea(H);
  if (qa < n * .1 || qa / ha < .86) return { q: null, gray: b, w, h };
  q = orderQuad(q);
  // 너무 찌그러진 모양은 버림
  for (let i = 0; i < 4; i++){
    const p = q[(i+3) % 4], c = q[i], nx = q[(i+1) % 4];
    const v1 = [p[0]-c[0], p[1]-c[1]], v2 = [nx[0]-c[0], nx[1]-c[1]];
    const cos = (v1[0]*v2[0] + v1[1]*v2[1]) / (Math.hypot(...v1) * Math.hypot(...v2) || 1);
    if (Math.abs(cos) > .77) return { q: null, gray: b, w, h };
  }
  return { q: q.map(([x, y]) => [x / w, y / h]), gray: b, w, h };
}
function polyArea(P){ let s = 0; for (let i = 0; i < P.length; i++){ const a = P[i], b = P[(i+1) % P.length]; s += a[0]*b[1] - b[0]*a[1] } return Math.abs(s) / 2 }
G.DetectorV1 = { findQuad };
})(window);
