// Renders the social preview card (docs/og-preview.png, 1200 x 630) with headless Chrome.
// Node stdlib only. Usage: node scripts/og-preview.mjs
// Env: CHROME_PATH points at a Chrome or Chromium binary when it is not in the default location.
// On macOS, keep the render off the foreground:
//   taskpolicy -c background nice -n 15 node scripts/og-preview.mjs
//
// The card markup below is served on 127.0.0.1, captured at 2x device scale and box filtered
// down to 1200 x 630, so the PNG depends only on this file, the installed fonts and the Chrome
// build. A throwaway Chrome profile in one temp folder is removed on exit, together with the
// local server, whether the run succeeds or fails.

import { createServer } from 'node:http';
import { spawn } from 'node:child_process';
import { createHash } from 'node:crypto';
import { inflateSync, deflateSync } from 'node:zlib';
import { existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = fileURLToPath(new URL('../', import.meta.url));
const OUTPUT = join(ROOT, 'docs', 'og-preview.png');
const WIDTH = 1200;
const HEIGHT = 630;
const SCALE = 2;

const CARD = `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>fold-lattice preview card</title>
<style>
  html, body { margin: 0; width: 1200px; height: 630px; overflow: hidden; }
  body { background: #0c0f14; color: #dfe6f3; font-family: ui-monospace, "SF Mono", "Cascadia Code", Menlo, Consolas, monospace; }
  .card { position: relative; box-sizing: border-box; width: 1200px; height: 630px; padding: 56px 72px; display: flex; flex-direction: column; }
  h1 { margin: 0; max-width: 620px; font-size: 116px; line-height: 1.04; font-weight: 700; letter-spacing: -0.055em; }
  h1 span { display: block; white-space: nowrap; }
  h1 em { font-style: normal; color: #4ecdc4; }
  .seq { display: flex; gap: 6px; margin-top: 50px; }
  .seq i { display: flex; align-items: center; justify-content: center; box-sizing: border-box; width: 36px; height: 36px; border-radius: 8px; font-style: normal; font-size: 18px; font-weight: 700; }
  .seq i.h { border: 1.5px solid #2a8a83; background: #164b48; color: #4ecdc4; }
  .seq i.p { border: 1.5px solid #26304a; background: #171e2b; color: #8fa0bd; }
  .chips { display: flex; flex-wrap: wrap; gap: 12px; margin-top: auto; max-width: 624px; }
  .chip { padding: 10px 18px; border: 1.5px solid #26304a; border-radius: 999px; background: #121721; color: #b9c4d8; font-size: 19px; font-weight: 600; }
  .brand { display: flex; align-items: center; gap: 16px; margin-top: 28px; }
  .brand svg { display: block; }
  .brand .name { font-size: 32px; font-weight: 700; letter-spacing: -0.03em; }
  .url { margin-left: auto; font-size: 21px; font-weight: 500; color: #8fa0bd; }
  .art { position: absolute; left: 704px; top: 56px; width: 424px; height: 440px; }
</style>
</head>
<body>
<svg class="art" viewBox="0 0 424 440" aria-hidden="true">
  <rect x="1" y="1" width="422" height="438" rx="20" fill="#121721" stroke="#26304a" stroke-width="2"/>
  <g stroke="#1b2333" stroke-width="1.5">
    <path d="M99 73V259M161 73V259M223 73V259M285 73V259M347 73V259"/>
    <path d="M68 104H378M68 166H378M68 228H378"/>
  </g>
  <path d="M99 104H347V228H99V166H285" fill="none" stroke="#4b5b78" stroke-width="4" stroke-linejoin="round" stroke-linecap="round"/>
  <g stroke="#e0564e" stroke-width="3" stroke-dasharray="5 5" stroke-linecap="round">
    <path d="M223 104V228"/>
    <path d="M285 104V228"/>
  </g>
  <g stroke="#0c0f14" stroke-width="3">
    <g fill="#4ecdc4">
      <circle cx="99" cy="104" r="17"/><circle cx="223" cy="104" r="17"/><circle cx="285" cy="104" r="17"/>
      <circle cx="347" cy="228" r="17"/><circle cx="285" cy="228" r="17"/><circle cx="223" cy="228" r="17"/>
      <circle cx="99" cy="228" r="17"/><circle cx="161" cy="166" r="17"/><circle cx="223" cy="166" r="17"/>
      <circle cx="285" cy="166" r="17"/>
    </g>
    <g fill="#56657f">
      <circle cx="161" cy="104" r="17"/><circle cx="347" cy="104" r="17"/><circle cx="347" cy="166" r="17"/>
      <circle cx="161" cy="228" r="17"/><circle cx="99" cy="166" r="17"/>
    </g>
  </g>
  <g font-size="16" font-weight="700" text-anchor="middle">
    <g fill="#0c0f14">
      <text x="99" y="110">H</text><text x="223" y="110">H</text><text x="285" y="110">H</text>
      <text x="347" y="234">H</text><text x="285" y="234">H</text><text x="223" y="234">H</text>
      <text x="99" y="234">H</text><text x="161" y="172">H</text><text x="223" y="172">H</text>
      <text x="285" y="172">H</text>
    </g>
    <g fill="#dfe6f3">
      <text x="161" y="110">P</text><text x="347" y="110">P</text><text x="347" y="172">P</text>
      <text x="161" y="234">P</text><text x="99" y="172">P</text>
    </g>
  </g>
  <path d="M24 296H400" stroke="#26304a" stroke-width="1.5"/>
  <path d="M60.0 296.0L63.2 292.7L66.3 289.8L69.5 287.6L72.7 286.1L75.8 285.6L79.0 286.1L82.2 287.5L85.3 289.9L88.5 292.9L91.7 296.5L94.8 300.3L98.0 304.2L101.2 307.8L104.3 311.0L107.5 313.6L110.7 315.4L113.8 316.4L117.0 316.5L120.2 315.9L123.3 314.6L126.5 312.8L129.7 310.7L132.8 308.5L136.0 306.6L139.2 305.0L142.3 303.9L145.5 303.5L148.7 303.9L151.8 305.0L155.0 306.9L158.2 309.4L161.3 312.4L164.5 315.7L167.7 319.1L170.8 322.5L174.0 325.5L177.2 328.2L180.3 330.3L183.5 331.8L186.7 332.6L189.8 332.8L193.0 332.4L196.2 331.6L199.3 330.5L202.5 329.2L205.7 328.1L208.8 327.1L212.0 326.5L215.2 326.3L218.3 326.7L221.5 327.6L224.7 329.1L227.8 331.0L231.0 333.4L234.2 336.0L237.3 338.8L240.5 341.6L243.7 344.3L246.8 346.7L250.0 348.7L253.2 350.3L256.3 351.5L259.5 352.3L262.7 352.6L265.8 352.7L269.0 352.5L272.2 352.2L275.3 351.9L278.5 351.7L281.7 351.7L284.8 352.0L288.0 352.6L291.2 353.5L294.3 354.8L297.5 356.4L300.7 358.2L303.8 360.1L307.0 362.2L310.2 364.3L313.3 366.2L316.5 368.1L319.7 369.7L322.8 371.2L326.0 372.4L329.2 373.4L332.3 374.3L335.5 375.0L338.7 375.7L341.8 376.3L345.0 377.1L348.2 377.9L351.3 378.8L354.5 379.9L357.7 381.1L360.8 382.5L364.0 384.0" fill="none" stroke="#8fa0bd" stroke-width="2.5" stroke-linejoin="round"/>
  <circle cx="364" cy="384" r="7" fill="#4ecdc4"/>
  <g font-size="14" fill="#8fa0bd">
    <text x="60" y="418">unfolded</text>
    <text x="364" y="418" text-anchor="end">native fold</text>
  </g>
</svg>
<main class="card">
  <h1><span>fold-</span><span><em>lattice</em></span></h1>
  <div class="seq" aria-hidden="true">
    <i class="h">H</i>
    <i class="p">P</i>
    <i class="h">H</i>
    <i class="h">H</i>
    <i class="p">P</i>
    <i class="p">P</i>
    <i class="h">H</i>
    <i class="h">H</i>
    <i class="h">H</i>
    <i class="p">P</i>
    <i class="h">H</i>
    <i class="p">P</i>
    <i class="h">H</i>
    <i class="h">H</i>
    <i class="h">H</i>
  </div>
  <div class="chips">
    <span class="chip">Replica exchange</span>
    <span class="chip">Folding funnels</span>
    <span class="chip">PDB export</span>
  </div>
  <div class="brand">
    <svg viewBox="0 0 48 48" width="46" height="46" aria-hidden="true"><rect x="1" y="1" width="46" height="46" rx="11" fill="#164b48" stroke="#2a8a83" stroke-width="2"/><path d="M11 33V15h16v10h10" fill="none" stroke="#4ecdc4" stroke-width="4" stroke-linecap="round" stroke-linejoin="round"/><circle cx="37" cy="25" r="4.5" fill="#e0564e"/></svg>
    <span class="name">fold-lattice</span>
    <span class="url">aariv.xyz/fold-lattice</span>
  </div>
</main>
</body>
</html>`;

/* ---------- PNG codec (8 bit RGB and RGBA, no interlacing) ---------- */

const SIGNATURE = Buffer.from([137, 80, 78, 71, 13, 10, 26, 10]);
const CRC_TABLE = new Int32Array(256);
for (let n = 0; n < 256; n += 1) {
  let c = n;
  for (let k = 0; k < 8; k += 1) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
  CRC_TABLE[n] = c;
}
function crc32(buf) {
  let c = -1;
  for (let i = 0; i < buf.length; i += 1) c = CRC_TABLE[(c ^ buf[i]) & 0xff] ^ (c >>> 8);
  return (c ^ -1) >>> 0;
}
function chunk(type, data) {
  const out = Buffer.alloc(12 + data.length);
  out.writeUInt32BE(data.length, 0);
  out.write(type, 4, 'ascii');
  data.copy(out, 8);
  out.writeUInt32BE(crc32(out.subarray(4, 8 + data.length)), 8 + data.length);
  return out;
}

function paeth(a, b, c) {
  const p = a + b - c;
  const pa = Math.abs(p - a);
  const pb = Math.abs(p - b);
  const pc = Math.abs(p - c);
  return pa <= pb && pa <= pc ? a : pb <= pc ? b : c;
}

function decodePng(buf) {
  if (!buf.subarray(0, 8).equals(SIGNATURE)) throw new Error('not a PNG file');
  let width = 0;
  let height = 0;
  let channels = 0;
  const idat = [];
  for (let offset = 8; offset + 12 <= buf.length;) {
    const length = buf.readUInt32BE(offset);
    const type = buf.toString('ascii', offset + 4, offset + 8);
    const data = buf.subarray(offset + 8, offset + 8 + length);
    if (crc32(buf.subarray(offset + 4, offset + 8 + length)) !== buf.readUInt32BE(offset + 8 + length)) {
      throw new Error(`corrupt ${type} chunk`);
    }
    if (type === 'IHDR') {
      width = data.readUInt32BE(0);
      height = data.readUInt32BE(4);
      const depth = data[8];
      const colorType = data[9];
      if (depth !== 8 || (colorType !== 2 && colorType !== 6)) throw new Error(`unsupported PNG format: depth ${depth}, type ${colorType}`);
      if (data[10] !== 0 || data[11] !== 0 || data[12] !== 0) throw new Error('unsupported PNG compression, filter or interlace');
      channels = colorType === 2 ? 3 : 4;
    } else if (type === 'IDAT') {
      idat.push(data);
    } else if (type === 'IEND') {
      break;
    }
    offset += 12 + length;
  }
  const raw = inflateSync(Buffer.concat(idat));
  const stride = width * channels;
  const pixels = Buffer.alloc(height * stride);
  let pos = 0;
  for (let y = 0; y < height; y += 1) {
    const filter = raw[pos];
    pos += 1;
    const row = pixels.subarray(y * stride, (y + 1) * stride);
    const prior = y ? pixels.subarray((y - 1) * stride, y * stride) : null;
    raw.copy(row, 0, pos, pos + stride);
    pos += stride;
    for (let x = 0; x < stride; x += 1) {
      const left = x >= channels ? row[x - channels] : 0;
      const up = prior ? prior[x] : 0;
      const corner = prior && x >= channels ? prior[x - channels] : 0;
      if (filter === 1) row[x] = (row[x] + left) & 0xff;
      else if (filter === 2) row[x] = (row[x] + up) & 0xff;
      else if (filter === 3) row[x] = (row[x] + ((left + up) >> 1)) & 0xff;
      else if (filter === 4) row[x] = (row[x] + paeth(left, up, corner)) & 0xff;
      else if (filter !== 0) throw new Error(`unsupported PNG filter ${filter}`);
    }
  }
  return { width, height, channels, pixels };
}

function encodePng({ width, height, channels, pixels }) {
  const stride = width * channels;
  const raw = Buffer.alloc((stride + 1) * height);
  for (let y = 0; y < height; y += 1) {
    raw[y * (stride + 1)] = 0;
    pixels.copy(raw, y * (stride + 1) + 1, y * stride, (y + 1) * stride);
  }
  const header = Buffer.alloc(13);
  header.writeUInt32BE(width, 0);
  header.writeUInt32BE(height, 4);
  header[8] = 8;
  header[9] = channels === 3 ? 2 : 6;
  return Buffer.concat([
    SIGNATURE,
    chunk('IHDR', header),
    chunk('IDAT', deflateSync(raw, { level: 9 })),
    chunk('IEND', Buffer.alloc(0)),
  ]);
}

/* Averages each SCALE x SCALE block. Colors are weighted by alpha so transparent edges stay clean. */
function downsample(image) {
  const { channels, pixels } = image;
  const width = image.width / SCALE;
  const height = image.height / SCALE;
  const opaque = channels === 3 || !pixels.some((v, i) => i % 4 === 3 && v !== 255);
  const outChannels = opaque ? 3 : 4;
  const out = Buffer.alloc(width * height * outChannels);
  for (let y = 0; y < height; y += 1) {
    for (let x = 0; x < width; x += 1) {
      let r = 0;
      let g = 0;
      let b = 0;
      let a = 0;
      for (let dy = 0; dy < SCALE; dy += 1) {
        for (let dx = 0; dx < SCALE; dx += 1) {
          const i = ((y * SCALE + dy) * image.width + x * SCALE + dx) * channels;
          const alpha = channels === 4 ? pixels[i + 3] : 255;
          r += pixels[i] * alpha;
          g += pixels[i + 1] * alpha;
          b += pixels[i + 2] * alpha;
          a += alpha;
        }
      }
      const o = (y * width + x) * outChannels;
      out[o] = Math.round(r / a);
      out[o + 1] = Math.round(g / a);
      out[o + 2] = Math.round(b / a);
      if (outChannels === 4) out[o + 3] = Math.round(a / (SCALE * SCALE));
    }
  }
  return { width, height, channels: outChannels, pixels: out };
}

/* ---------- Capture ---------- */

function findChrome() {
  const candidates = [
    process.env.CHROME_PATH,
    '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
    '/Applications/Chromium.app/Contents/MacOS/Chromium',
    '/usr/bin/google-chrome',
    '/usr/bin/google-chrome-stable',
    '/usr/bin/chromium',
    '/usr/bin/chromium-browser',
  ].filter(Boolean);
  const found = candidates.find((p) => existsSync(p));
  if (!found) throw new Error('Chrome not found; set CHROME_PATH to a Chrome or Chromium binary');
  return found;
}

function serveCard(html) {
  const body = Buffer.from(html, 'utf8');
  const server = createServer((req, res) => {
    res.writeHead(200, { 'content-type': 'text/html; charset=utf-8', 'cache-control': 'no-store', 'content-length': body.length });
    res.end(body);
  });
  return new Promise((resolvePromise, reject) => {
    server.once('error', reject);
    server.listen(0, '127.0.0.1', () => resolvePromise({ server, url: `http://127.0.0.1:${server.address().port}/` }));
  });
}

function capture(url, workDir) {
  const shot = join(workDir, 'capture.png');
  const args = [
    '--headless=new',
    `--user-data-dir=${join(workDir, 'profile')}`,
    `--screenshot=${shot}`,
    `--window-size=${WIDTH},${HEIGHT}`,
    `--force-device-scale-factor=${SCALE}`,
    '--hide-scrollbars',
    '--no-first-run',
    '--no-default-browser-check',
    '--disable-extensions',
    '--disable-sync',
    '--disable-background-networking',
    '--disable-component-update',
    '--metrics-recording-only',
    '--mute-audio',
    '--lang=en-US',
    '--virtual-time-budget=2000',
    '--run-all-compositor-stages-before-draw',
    url,
  ];
  return new Promise((resolvePromise, reject) => {
    const chrome = spawn(findChrome(), args, { stdio: 'ignore' });
    const timer = setTimeout(() => {
      chrome.kill('SIGKILL');
      reject(new Error('Chrome capture timed out'));
    }, 60000);
    chrome.once('error', (err) => {
      clearTimeout(timer);
      reject(err);
    });
    chrome.once('exit', (code) => {
      clearTimeout(timer);
      if (code === 0 && existsSync(shot)) resolvePromise(readFileSync(shot));
      else reject(new Error(`Chrome capture failed (exit ${code})`));
    });
  });
}

async function main() {
  const workDir = mkdtempSync(join(tmpdir(), 'og-preview-'));
  let handle = null;
  try {
    handle = await serveCard(CARD);
    const shot = await capture(handle.url, workDir);
    const image = decodePng(shot);
    if (image.width !== WIDTH * SCALE || image.height !== HEIGHT * SCALE) {
      throw new Error(`captured ${image.width}x${image.height}, expected ${WIDTH * SCALE}x${HEIGHT * SCALE}`);
    }
    const png = encodePng(downsample(image));
    mkdirSync(dirname(OUTPUT), { recursive: true });
    writeFileSync(OUTPUT, png);
    console.log(`${OUTPUT} ${WIDTH}x${HEIGHT} ${png.length} bytes sha256 ${createHash('sha256').update(png).digest('hex')}`);
  } finally {
    if (handle) {
      handle.server.closeAllConnections();
      await new Promise((done) => handle.server.close(done));
    }
    rmSync(workDir, { recursive: true, force: true });
  }
}

for (const signal of ['SIGINT', 'SIGTERM']) {
  process.on(signal, () => process.exit(130));
}

main().catch((err) => {
  console.error(err.message);
  process.exit(1);
});
