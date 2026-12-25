// Six stands in one hall. Each is a pure function of u in [0, 1), so every loop can be filmed frame by frame.
import * as THREE from 'three';
import { GLTFLoader } from 'three/addons/loaders/GLTFLoader.js';

const TAU = Math.PI * 2, FLOOR = -3;
const V = (x, y, z = 0) => new THREE.Vector3(x, y, z), clamp = x => Math.min(1, Math.max(0, x)), mix = THREE.MathUtils.lerp;
export const ease = (u, a, b) => { const x = clamp((u - a) / (b - a)); return x * x * x * (x * (6 * x - 15) + 10); };
const hash = (i, k = 0) => { const x = Math.sin(i * 127.1 + k * 311.7) * 43758.5453; return x - Math.floor(x); };
const during = (a, b, w = 0.05) => u => ease(u, a, a + w) * (1 - ease(u, b - w, b));
const AF = new THREE.Color(0xd3122f), SR = new THREE.Color(0x4f9be8), GOLD = new THREE.Color(0xe0b878), PEARL = new THREE.Color(0xe9e3da), SMOKE = new THREE.Color(0x2b3346);
const gold = o => new THREE.MeshPhysicalMaterial({ color: 0xd2a767, metalness: 1, roughness: 0.2, clearcoat: 0.7, clearcoatRoughness: 0.15, ...o });
const gem = o => new THREE.MeshPhysicalMaterial({ roughness: 0.16, clearcoat: 1, clearcoatRoughness: 0.05, ...o });
const glass = o => new THREE.MeshPhysicalMaterial({ color: 0xffffff, transmission: 1, roughness: 0.03, ior: 1.45, thickness: 0.6, dispersion: 5, attenuationColor: 0xcfe2ff, attenuationDistance: 8, ...o });
function mesh(geometry, material, at) { const m = new THREE.Mesh(geometry, material); if (at) m.position.copy(at); m.castShadow = m.receiveShadow = true; return m; }
const hoop = (r, w, y, m = gold()) => { const x = mesh(new THREE.TorusGeometry(r, w, 20, 240), m); x.rotation.x = Math.PI / 2; x.position.y = y; return x; };
const plinth = (g, r) => g.add(mesh(new THREE.CylinderGeometry(r, r + 0.12, 0.2, 160), gem({ color: 0x10141f, roughness: 0.28 }), V(0, FLOOR + 0.1)), hoop(r + 0.02, 0.03, FLOOR + 0.2), hoop(r + 0.13, 0.022, FLOOR + 0.03));
function many(count, geometry, material) {
  const it = new THREE.InstancedMesh(geometry, material, count), o = new THREE.Object3D(); it.frustumCulled = false; it.castShadow = true;
  for (let i = 0; i < count; i++) it.setColorAt(i, PEARL);
  it.put = (i, p, s, c) => { o.position.copy(p); typeof s === 'number' ? o.scale.setScalar(Math.max(s, 1e-4)) : o.scale.copy(s); o.updateMatrix(); it.setMatrixAt(i, o.matrix); if (c) it.setColorAt(i, c); };
  it.done = () => { it.instanceMatrix.needsUpdate = true; it.instanceColor.needsUpdate = true; }; return it;
}
const p = V(0, 0), s3 = V(1, 1, 1), c = new THREE.Color();

// ---------------------------------------- the heart, its left atrium solid, inside an irregular rhythm
const BEATS = [0.05, 0.155, 0.31, 0.385, 0.53, 0.70, 0.78, 0.915]; // uneven on purpose, as in fibrillation
const beat = u => BEATS.reduce((a, b) => { const d = u - b - Math.round(u - b); return a + Math.exp(-d * d * 1400) - 0.18 * Math.exp(-((d - 0.022) ** 2) * 3000); }, 0);
export function heart({ model }) {
  const g = new THREE.Group(), body = new THREE.Group(), inner = model.clone(true), box = new THREE.Box3().setFromObject(inner), mid = box.getCenter(V(0, 0)), k = 4.9 / box.getSize(V(0, 0)).y;
  inner.position.copy(mid).multiplyScalar(-k); inner.scale.setScalar(k); body.add(inner); body.position.y = 0.15; g.add(body); plinth(g, 2.5);
  const veil = colour => new THREE.ShaderMaterial({ transparent: true, depthWrite: false, side: THREE.DoubleSide, blending: THREE.AdditiveBlending, uniforms: { colour: { value: new THREE.Color(colour) }, lift: { value: 1 } },
    vertexShader: 'varying vec3 n; varying vec3 e; void main(){ vec4 m = modelViewMatrix * vec4(position, 1.0); n = normalize(normalMatrix * normal); e = normalize(-m.xyz); gl_Position = projectionMatrix * m; }',
    fragmentShader: 'uniform vec3 colour; uniform float lift; varying vec3 n; varying vec3 e; void main(){ float f = pow(1.0 - abs(dot(normalize(n), normalize(e))), 2.4); gl_FragColor = vec4(colour * (0.035 + f * 0.85) * lift, 1.0); }' });
  const cold = veil(0x5f8fd0), warm = veil(0xd9a35c), ruby = gem({ color: 0x9d0a22, emissive: 0x8a0418, emissiveIntensity: 0.5, roughness: 0.24, sheen: 0.6, sheenColor: 0xff8a7a });
  let atrium; inner.traverse(o => { if (!o.isMesh) return; const name = (o.name + (o.parent?.name || '')); if (/left_cardiac_atrium/.test(name)) { o.material = ruby; atrium = o; o.castShadow = true; } else o.material = /valve|papillary/.test(name) ? warm : cold; });
  inner.updateMatrixWorld(true);
  const N = 900, line = new Float32Array(N * 3), geo = new THREE.BufferGeometry(); const trace = [];
  for (const [r, y, w, m] of [[3.35, -0.1, 0.028, gem({ color: 0xff3d55, emissive: 0xff1f3d, emissiveIntensity: 1.5 })]]) {
    const pts = Array.from({ length: N }, (_, i) => { const t = i / N, a = t * TAU, wave = 0.05 * Math.sin(t * TAU * 47) + 0.035 * Math.sin(t * TAU * 61 + 1); return V(Math.cos(a) * r, y + beat(t) * 0.95 + wave, Math.sin(a) * r); });
    const tube = mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts, true), 1800, w, 8, true), m); tube.castShadow = false; trace.push(tube); g.add(tube);
  }
  g.add(hoop(3.35, 0.008, -0.1), hoop(3.62, 0.02, -0.1));
  const spark = many(420, new THREE.SphereGeometry(0.018, 8, 6), new THREE.MeshBasicMaterial({ color: 0xffb08a })); g.add(spark);
  const tags = [{ text: 'left atrium', cls: 'big carmine', at: V(-0.2, 3.05, 0), show: () => 1 }];
  return { group: g, tags, z: 12.6, update(u) {
    const b = beat(u); body.scale.setScalar(1 + 0.022 * b); ruby.emissiveIntensity = 0.35 + 0.9 * Math.max(0, b); cold.uniforms.lift.value = 0.85 + 0.35 * Math.max(0, b);
    body.rotation.y = Math.sin(u * TAU) * 0.42 + 2.5; trace.forEach(t => { t.rotation.y = u * TAU; });
    for (let i = 0; i < 420; i++) { const a = hash(i) * TAU + u * TAU * (hash(i, 3) > 0.5 ? 1 : -1), r = 2.2 + hash(i, 1) * 2.2, y = -2.4 + hash(i, 2) * 5; spark.put(i, p.set(Math.cos(a) * r, y + 0.12 * Math.sin(u * TAU + i), Math.sin(a) * r), 0.4 + hash(i, 4)); } spark.done();
  } };
}

// ---------------------------------------- 247 comparisons between two datasets, four of them the same person
export function twins({ evidence }) {
  const g = new THREE.Group(), { r, rows, cols } = evidence.pairs, all = r.flatMap((a, i) => a.map((x, j) => ({ x, i, j }))).sort((a, b) => b.x - a.x), n = all.length, w = 0.37;
  const it = many(n, new THREE.CylinderGeometry(0.135, 0.135, 1, 6), gem({ metalness: 0.15 })), cap = many(n, new THREE.SphereGeometry(0.105, 24, 16), gem({ metalness: 0.2 })); g.add(it, cap);
  g.add(mesh(new THREE.BoxGeometry(19 * w + 0.5, 0.2, 13 * w + 0.5), gem({ color: 0x10141f, roughness: 0.3 }), V(0, FLOOR + 0.1)), mesh(new THREE.BoxGeometry(19 * w + 0.56, 0.03, 13 * w + 0.56), gold(), V(0, FLOOR + 0.02)));
  const at = q => [(q.i - 9) * w, (q.j - 6) * w], high = x => 0.12 + Math.max(0, x) * 4.7, base = FLOOR + 0.2;
  const halo = all.slice(0, 4).map(q => { const [x, z] = at(q), h = hoop(0.3, 0.02, 0); h.position.set(x, base + high(q.x), z); g.add(h); return h; });
  const tags = all.slice(0, 5).map((q, k) => { const [x, z] = at(q); return { text: q.x.toFixed(2), cls: k < 4 ? 'big carmine' : 'ice', at: V(x, base + high(q.x) + 0.48, z), show: during(0.34, 0.95) }; });
  return { group: g, tags, z: 14.6, lift: 4.6, mid: -0.9, update(u) {
    const down = 1 - ease(u, 0.94, 1);
    all.forEach((q, k) => { const [x, z] = at(q), t = ease(u, 0.02 + (q.i + q.j) / 32 * 0.2, 0.2 + (q.i + q.j) / 32 * 0.2) * down, h = Math.max(0.04, high(q.x) * t); c.copy(k < 4 ? AF : SR); if (k >= 4) c.lerp(SMOKE, 0.72 - Math.max(0, q.x)); it.put(k, p.set(x, base + h / 2, z), s3.set(1, h, 1), c); cap.put(k, p.set(x, base + h, z), 1, k < 4 ? GOLD : c); });
    it.done(); cap.done(); halo.forEach((h, k) => { h.scale.setScalar(Math.max(0.01, ease(u, 0.36, 0.46) * down * (1 + 0.12 * Math.sin(u * TAU * 4 + k)))); }); g.rotation.y = -0.5 + Math.sin(u * TAU) * 0.16;
  } };
}

// ---------------------------------------- scan days as an abacus, one rod for each day
export function calendar({ evidence }) {
  const g = new THREE.Group(), sets = Object.entries(evidence.scans), items = [], tags = [], rings = [], R = 0.104;
  sets.forEach(([id, days], row) => {
    const y = 1.72 - row * 1.5, step = Math.min(0.62, 6.2 / days.length), mixed = days.filter(d => d[1] && d[2]).length;
    g.add(mesh(new THREE.BoxGeometry(6.9, 0.05, 0.5), gem({ color: 0x141a28, roughness: 0.25 }), V(0, y - 0.05)), mesh(new THREE.BoxGeometry(6.94, 0.014, 0.54), gold(), V(0, y - 0.082)));
    days.forEach(([, af, sr], k) => { const x = (k - (days.length - 1) / 2) * step, tall = Math.max(3, af + sr) * R * 2 + 0.1; g.add(mesh(new THREE.CylinderGeometry(0.014, 0.014, tall, 12), gold(), V(x, y + tall / 2)));
      if (af && sr) { const h = mesh(new THREE.TorusGeometry(0.2, 0.013, 12, 60), gold()); h.rotation.x = Math.PI / 2; h.position.set(x, y + 0.02, 0); g.add(h); rings.push(h); }
      for (let m = 0; m < af + sr; m++) items.push({ x, y: y + R + m * R * 2, colour: m < sr ? SR : AF, order: (row * 0.1 + k / days.length * 0.3) }); });
    tags.push({ text: id, at: V(-2.7, y + 1.1, 0.3), show: () => 1 }, { text: mixed ? `${mixed} of ${days.length} days shared` : 'no shared day', cls: mixed ? 'brass' : 'carmine', at: V(2.45, y + 1.1, 0.3), show: during(0.45, 0.96) });
  });
  const it = many(items.length, new THREE.SphereGeometry(R, 32, 24), gem({ metalness: 0.1 })); g.add(it);
  return { group: g, tags, z: 13.4, small: 1.05, mid: -0.2, update(u) {
    items.forEach((b, i) => { const t = ease(u, b.order * 0.6, b.order * 0.6 + 0.16), out = ease(u, 0.95, 1); it.put(i, p.set(b.x, b.y + (1 - t) * 2.6 + out * 0.3, 0), t * (1 - out), b.colour); }); it.done();
    rings.forEach((h, i) => h.scale.setScalar(0.9 + 0.12 * Math.sin(u * TAU * 3 + i))); g.rotation.y = Math.sin(u * TAU) * 0.14;
  } };
}

// ---------------------------------------- every gene in the meta-analysis; depth is only decoration
export function genes({ evidence }) {
  const g = new THREE.Group(), G = evidence.genes, n = G.n, pos = new Float32Array(n * 3), col = new Float32Array(n * 3), core = [];
  const X = v => v * 1.75, Y = v => FLOOR + 0.35 + v * 0.72;
  for (let i = 0; i < n; i++) { const r = Math.sqrt(hash(i, 5)) * 1.5, z = (hash(i, 6) - 0.5) * 2 * r; pos.set([X(G.g[i]), Y(G.p[i]), z], i * 3); c.copy(G.g[i] > 0 ? AF : SR).lerp(PEARL, 0.35).multiplyScalar(0.16 + 0.16 * Math.min(2.5, G.p[i])); col.set([c.r, c.g, c.b], i * 3); if (G.inti[i]) core.push({ x: X(G.g[i]), y: Y(G.p[i]), z, up: G.g[i] > 0 }); }
  const geo = new THREE.BufferGeometry(); geo.setAttribute('position', new THREE.BufferAttribute(pos, 3)); geo.setAttribute('color', new THREE.BufferAttribute(col, 3));
  const dust = new THREE.Points(geo, new THREE.ShaderMaterial({ transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, uniforms: { grow: { value: 1 } }, vertexShader: `attribute vec3 color; varying vec3 c; uniform float grow; void main(){ c = color; vec3 q = position; q.y = mix(${FLOOR.toFixed(1)}, q.y, grow); q.x *= mix(0.2, 1.0, grow); vec4 m = modelViewMatrix * vec4(q, 1.0); gl_PointSize = 62.0 / -m.z; gl_Position = projectionMatrix * m; }`, fragmentShader: 'varying vec3 c; void main(){ float d = length(gl_PointCoord - 0.5); gl_FragColor = vec4(c * smoothstep(0.5, 0.05, d), 1.0); }' })); dust.frustumCulled = false; g.add(dust);
  const it = many(core.length, new THREE.SphereGeometry(0.066, 24, 18), gem({ emissive: 0x220308, metalness: 0.2 })); g.add(it); plinth(g, 3.1);
  const tags = [{ text: `${G.up} higher in AF`, cls: 'big carmine', at: V(2.5, 2.9), show: during(0.4, 0.95) }, { text: `${G.core - G.up} lower`, cls: 'big ice', at: V(-2.5, 2.9), show: during(0.4, 0.95) }];
  return { group: g, tags, z: 12.8, update(u) { const t = ease(u, 0.02, 0.32) * (1 - ease(u, 0.94, 1)); dust.material.uniforms.grow.value = t; core.forEach((b, i) => it.put(i, p.set(b.x * mix(0.2, 1, t), mix(FLOOR, b.y, t), b.z), ease(u, 0.26 + hash(i) * 0.1, 0.4 + hash(i) * 0.1) * (1 - ease(u, 0.93, 0.98)), b.up ? AF : SR)); it.done(); g.rotation.y = Math.sin(u * TAU) * 0.42; } };
}

// ---------------------------------------- one bead for each published claim; the ones that replicate rise
export function claims({ evidence }) {
  const g = new THREE.Group(), { n, replicated } = evidence.claims, order = [...Array(n).keys()].sort((a, b) => hash(a, 7) - hash(b, 7)), hit = new Set(order.slice(0, replicated)), R = 3.35;
  const it = many(n, new THREE.SphereGeometry(0.085, 28, 20), gem({ metalness: 0.15 })), stem = many(replicated, new THREE.CylinderGeometry(0.011, 0.011, 1, 8), gold()); g.add(it, stem); plinth(g, R + 0.25);
  const tags = [{ text: `${replicated} replicated`, cls: 'big brass', at: V(0, 2.75), show: during(0.42, 0.95) }, { text: `${n - replicated} did not`, cls: 'ice', at: V(0, 2.2), show: during(0.42, 0.95) }];
  return { group: g, tags, z: 14.2, lift: 3.0, mid: -0.6, update(u) {
    let k = 0; for (let i = 0; i < n; i++) { const a = i * 2.399963, r = R * Math.sqrt((i + 0.5) / n), x = Math.cos(a) * r, z = Math.sin(a) * r, on = hit.has(i), t = on ? ease(u, 0.16 + hash(i, 1) * 0.16, 0.36 + hash(i, 1) * 0.16) * (1 - ease(u, 0.93, 1)) : 0, h = t * (1.5 + hash(i, 2) * 2.6 + 0.09 * Math.sin(u * TAU * 2 + i)), y = FLOOR + 0.29;
      c.copy(SR).lerp(SMOKE, 0.62); if (on) c.lerp(GOLD, t); it.put(i, p.set(x, y + h, z), on ? 1 + 0.35 * t : 0.92, c); if (on) stem.put(k++, p.set(x, y + h / 2, z), s3.set(1, Math.max(h, 1e-3), 1), GOLD); }
    it.done(); stem.done(); g.rotation.y = u * TAU / 4;
  } };
}

// ---------------------------------------- one bead for each patient in the five external cohorts
export function trial({ evidence }) {
  const g = new THREE.Group(), C = evidence.cohorts, items = [], bars = [], tags = [], Y = v => -0.35 + v * 1.62;
  C.forEach((k, i) => {
    const x = (i - 2) * 1.42; g.add(mesh(new THREE.BoxGeometry(1.2, 5.1, 0.05), glass({ thickness: 0.12, roughness: 0.42, clearcoat: 0, specularIntensity: 0.35, dispersion: 0 }), V(x, -0.3, -0.42)), mesh(new THREE.BoxGeometry(1.24, 0.05, 0.6), gold(), V(x, FLOOR + 0.05, -0.2)), mesh(new THREE.BoxGeometry(1.2, 0.02, 0.06), gold(), V(x, 2.26, -0.42)));
    [['sr', SR, -0.29], ['af', AF, 0.29]].forEach(([key, colour, dx]) => { const bins = {}; k[key].forEach(v => { const b = Math.round(v / 0.1), m = bins[b] = (bins[b] ?? -1) + 1; items.push({ x: x + dx + (m % 2 ? 1 : -1) * Math.ceil(m / 2) * 0.13, y: Y(v), z: 0, colour, i }); }); bars.push(mesh(new THREE.BoxGeometry(0.46, 0.032, 0.1), gold(), V(x + dx, Y(k[key].reduce((a, b) => a + b) / k[key].length), 0.08))); });
    tags.push({ text: k.id, cls: 'tiny', at: V(x, 2.52), show: () => 1 }, { text: `AUC ${k.auc.toFixed(2)}`, cls: k.auc > 0.8 ? 'brass' : 'ice', at: V(x, FLOOR - 0.28, 0.3), show: during(0.46, 0.96) });
  });
  bars.forEach(b => g.add(b)); const it = many(items.length, new THREE.SphereGeometry(0.074, 28, 20), gem({ metalness: 0.1 })); g.add(it);
  return { group: g, tags, z: 13.2, small: 1.12, update(u) {
    const out = ease(u, 0.95, 1); items.forEach((b, i) => { const t = ease(u, b.i * 0.045 + hash(i) * 0.05, 0.14 + b.i * 0.045 + hash(i) * 0.05); it.put(i, p.set(b.x, mix(3.6, b.y, t), b.z), t * (1 - out), b.colour); }); it.done();
    bars.forEach((b, i) => { b.scale.x = Math.max(0.001, ease(u, 0.36 + i * 0.012, 0.46 + i * 0.012) * (1 - out)); }); g.rotation.y = Math.sin(u * TAU) * 0.13;
  } };
}
export const loadHeart = () => new GLTFLoader().loadAsync('models/heart.glb').then(m => m.scene);
