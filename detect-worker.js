// 문서 찾기를 화면과 다른 스레드에서 돌림: 화면은 계속 부드럽고, 찾기는 쉬지 않고 반복
importScripts('detector.js');
self.onmessage = e => {
  const { id, px, w, h, book, prev } = e.data;
  let out;
  try {
    const r = Detector.detect(new Uint8ClampedArray(px), w, h, { book, prev });
    out = { id, q: r.q, score: r.score, gray: r.gray, w: r.w, h: r.h };
    self.postMessage(out, [r.gray.buffer]);
  } catch (err){
    self.postMessage({ id, q: null, error: String(err) });
  }
};
