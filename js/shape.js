/* Gaussian shape and pharmacophore ("colour") overlap, and the pose search
   that maximises it. Pure JS, no dependencies - this is the piece RDKit's
   rdShapeAlign does natively, which is not available in the WASM build.

   Model (Grant & Pickup / shape-it):
     every heavy atom carries a spherical Gaussian of height p = 2.7 and
     width alpha = pi * (3p / (4 pi R^3))^(2/3), R = 1.7 A
     colour features use alpha = 2.0, as RDKit does

     overlap of two Gaussians
       V_ij = p^2 * (pi / (ai + aj))^(3/2) * exp(-ai*aj/(ai+aj) * d^2)

     the volume of a molecule is the sum over its own pairs, the overlap of
     two molecules the sum over cross pairs (first-order expansion - the
     higher-order inclusion/exclusion terms are dropped, as in shape-it), and

       Tanimoto = Vab / (Vaa + Vbb - Vab)

   Colour features use the same maths with alpha = 2.0, and only like types
   overlap: donor with donor, acceptor with acceptor, and so on. */

const P_GAUSS = 2.7;
const R_SHAPE = 1.7;

function alphaFor(radius) {
  return Math.PI * Math.pow((3 * P_GAUSS) / (4 * Math.PI * radius ** 3), 2 / 3);
}
const A_SHAPE = alphaFor(R_SHAPE);
/* RDKit's own colour Gaussians use alpha = 2.0 exactly (read off
   ShapeInput.alpha_vector), which is a hair wider than the 1.0 A sphere this
   formula would give. Match it rather than derive it. */
const A_COLOUR = 2.0;

/* Pair prefactor and exponent for two equal-alpha Gaussians. */
function pairConstants(alpha) {
  const k = (alpha * alpha) / (alpha + alpha);
  const pre = P_GAUSS * P_GAUSS * Math.pow(Math.PI / (alpha + alpha), 1.5);
  return { k, pre };
}
const SHAPE_C = pairConstants(A_SHAPE);
const COLOUR_C = pairConstants(A_COLOUR);

/* ----------------------------------------------------------------- sets */

/** A set of points to overlay: xyz triples, plus a type per point
 *  (-1 for shape atoms, 0..5 for colour features). */
function makeSet(coords, types) {
  return { xyz: Float64Array.from(coords), type: Int8Array.from(types || []) };
}

function selfOverlap(set, constants, typed) {
  const { xyz, type } = set;
  const n = xyz.length / 3;
  const { k, pre } = constants;
  let total = 0;
  for (let i = 0; i < n; i += 1) {
    for (let j = 0; j < n; j += 1) {
      if (typed && type[i] !== type[j]) continue;
      const dx = xyz[3 * i] - xyz[3 * j];
      const dy = xyz[3 * i + 1] - xyz[3 * j + 1];
      const dz = xyz[3 * i + 2] - xyz[3 * j + 2];
      total += pre * Math.exp(-k * (dx * dx + dy * dy + dz * dz));
    }
  }
  return total;
}

/** Cross overlap of two already-positioned sets. */
function crossOverlap(a, b, constants, typed) {
  const { k, pre } = constants;
  const na = a.xyz.length / 3;
  const nb = b.xyz.length / 3;
  let total = 0;
  for (let i = 0; i < na; i += 1) {
    const ax = a.xyz[3 * i];
    const ay = a.xyz[3 * i + 1];
    const az = a.xyz[3 * i + 2];
    const at = a.type[i];
    for (let j = 0; j < nb; j += 1) {
      if (typed && at !== b.type[j]) continue;
      const dx = ax - b.xyz[3 * j];
      const dy = ay - b.xyz[3 * j + 1];
      const dz = az - b.xyz[3 * j + 2];
      const d2 = dx * dx + dy * dy + dz * dz;
      if (k * d2 > 25) continue; // exp(-25) is nothing
      total += pre * Math.exp(-k * d2);
    }
  }
  return total;
}

/* ------------------------------------------------------------ geometry */

function centroid(xyz) {
  const n = xyz.length / 3;
  const c = [0, 0, 0];
  for (let i = 0; i < n; i += 1) {
    c[0] += xyz[3 * i];
    c[1] += xyz[3 * i + 1];
    c[2] += xyz[3 * i + 2];
  }
  return n ? [c[0] / n, c[1] / n, c[2] / n] : c;
}

function translate(xyz, v) {
  const out = new Float64Array(xyz.length);
  for (let i = 0; i < xyz.length; i += 3) {
    out[i] = xyz[i] + v[0];
    out[i + 1] = xyz[i + 1] + v[1];
    out[i + 2] = xyz[i + 2] + v[2];
  }
  return out;
}

/** Symmetric 3x3 eigen-decomposition by Jacobi rotations. */
function jacobiEigen(m) {
  const a = [m[0].slice(), m[1].slice(), m[2].slice()];
  let v = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  for (let sweep = 0; sweep < 24; sweep += 1) {
    let off = 0;
    for (let p = 0; p < 3; p += 1) {
      for (let q = p + 1; q < 3; q += 1) off += a[p][q] * a[p][q];
    }
    if (off < 1e-14) break;
    for (let p = 0; p < 3; p += 1) {
      for (let q = p + 1; q < 3; q += 1) {
        if (Math.abs(a[p][q]) < 1e-18) continue;
        const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1);
        const s = t * c;
        for (let i = 0; i < 3; i += 1) {
          const aip = a[i][p];
          const aiq = a[i][q];
          a[i][p] = c * aip - s * aiq;
          a[i][q] = s * aip + c * aiq;
        }
        for (let i = 0; i < 3; i += 1) {
          const api = a[p][i];
          const aqi = a[q][i];
          a[p][i] = c * api - s * aqi;
          a[q][i] = s * api + c * aqi;
          const vip = v[i][p];
          const viq = v[i][q];
          v[i][p] = c * vip - s * viq;
          v[i][q] = s * vip + c * viq;
        }
      }
    }
  }
  const vals = [a[0][0], a[1][1], a[2][2]];
  const order = [0, 1, 2].sort((i, j) => vals[j] - vals[i]);
  const axes = order.map((k) => [v[0][k], v[1][k], v[2][k]]);
  // right-handed frame
  const cross = [
    axes[0][1] * axes[1][2] - axes[0][2] * axes[1][1],
    axes[0][2] * axes[1][0] - axes[0][0] * axes[1][2],
    axes[0][0] * axes[1][1] - axes[0][1] * axes[1][0],
  ];
  if (cross[0] * axes[2][0] + cross[1] * axes[2][1] + cross[2] * axes[2][2] < 0) {
    axes[2] = axes[2].map((x) => -x);
  }
  return axes;
}

/** Rotation matrix that takes the point cloud's principal axes onto x, y, z. */
function inertialFrame(xyz) {
  const c = centroid(xyz);
  const n = xyz.length / 3;
  const m = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < n; i += 1) {
    const d = [xyz[3 * i] - c[0], xyz[3 * i + 1] - c[1], xyz[3 * i + 2] - c[2]];
    for (let p = 0; p < 3; p += 1) {
      for (let q = 0; q < 3; q += 1) m[p][q] += d[p] * d[q];
    }
  }
  return { axes: jacobiEigen(m), centre: c };
}

/** Apply rows-as-axes rotation about the centre, writing a new array. */
function applyFrame(xyz, axes, centre) {
  const out = new Float64Array(xyz.length);
  for (let i = 0; i < xyz.length; i += 3) {
    const d = [xyz[i] - centre[0], xyz[i + 1] - centre[1], xyz[i + 2] - centre[2]];
    for (let p = 0; p < 3; p += 1) {
      out[i + p] = axes[p][0] * d[0] + axes[p][1] * d[1] + axes[p][2] * d[2];
    }
  }
  return out;
}

function quatToMatrix(q) {
  let [w, x, y, z] = q;
  const n = Math.hypot(w, x, y, z) || 1;
  w /= n; x /= n; y /= n; z /= n;
  return [
    [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
    [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
    [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
  ];
}

function transform(xyz, rot, shift) {
  const out = new Float64Array(xyz.length);
  for (let i = 0; i < xyz.length; i += 3) {
    const x = xyz[i];
    const y = xyz[i + 1];
    const z = xyz[i + 2];
    out[i] = rot[0][0] * x + rot[0][1] * y + rot[0][2] * z + shift[0];
    out[i + 1] = rot[1][0] * x + rot[1][1] * y + rot[1][2] * z + shift[1];
    out[i + 2] = rot[2][0] * x + rot[2][1] * y + rot[2][2] * z + shift[2];
  }
  return out;
}

/* ----------------------------------------------------- Nelder-Mead (7D) */

function nelderMead(fn, start, steps, maxEvals) {
  const n = start.length;
  const simplex = [start.slice()];
  for (let i = 0; i < n; i += 1) {
    const p = start.slice();
    p[i] += steps[i];
    simplex.push(p);
  }
  let values = simplex.map(fn);
  let evals = values.length;
  const centroidOf = (pts) => {
    const c = new Array(n).fill(0);
    pts.forEach((p) => p.forEach((v, i) => { c[i] += v / pts.length; }));
    return c;
  };
  while (evals < maxEvals) {
    const order = values.map((v, i) => i).sort((a, b) => values[b] - values[a]);
    const best = order[0];
    const worst = order[order.length - 1];
    const second = order[order.length - 2];
    if (Math.abs(values[best] - values[worst]) < 1e-7) break;
    const c = centroidOf(order.slice(0, -1).map((i) => simplex[i]));
    const reflect = c.map((v, i) => v + (v - simplex[worst][i]));
    const fr = fn(reflect); evals += 1;
    if (fr > values[second]) {
      if (fr > values[best]) {
        const expand = c.map((v, i) => v + 2 * (v - simplex[worst][i]));
        const fe = fn(expand); evals += 1;
        if (fe > fr) { simplex[worst] = expand; values[worst] = fe; continue; }
      }
      simplex[worst] = reflect; values[worst] = fr; continue;
    }
    const contract = c.map((v, i) => v + 0.5 * (simplex[worst][i] - v));
    const fc = fn(contract); evals += 1;
    if (fc > values[worst]) { simplex[worst] = contract; values[worst] = fc; continue; }
    for (let i = 0; i < simplex.length; i += 1) {
      if (i === best) continue;
      simplex[i] = simplex[i].map((v, k) => simplex[best][k] + 0.5 * (v - simplex[best][k]));
      values[i] = fn(simplex[i]); evals += 1;
    }
  }
  let bi = 0;
  values.forEach((v, i) => { if (v > values[bi]) bi = i; });
  return { params: simplex[bi], value: values[bi] };
}

/* ------------------------------------------------------------- scoring */

/** Reference set, prepared once and reused for every probe. */
function prepareReference(heavyXyz, featureXyz, featureTypes) {
  const frame = inertialFrame(heavyXyz);
  const shape = makeSet(applyFrame(heavyXyz, frame.axes, frame.centre), []);
  const colour = makeSet(
    featureXyz.length ? applyFrame(Float64Array.from(featureXyz), frame.axes, frame.centre) : [],
    featureTypes,
  );
  return {
    shape,
    colour,
    vSelfShape: selfOverlap(shape, SHAPE_C, false),
    vSelfColour: selfOverlap(colour, COLOUR_C, true),
    frame,
  };
}

const FLIPS = [
  [1, 0, 0, 0],                                   // identity
  [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1],       // 180 about x, y, z
  [Math.SQRT1_2, 0, 0, Math.SQRT1_2],             // 90 about z
  [Math.SQRT1_2, 0, Math.SQRT1_2, 0],             // 90 about y
];

/* Overlap of a transformed probe against a fixed reference, computed without
   allocating: the probe atom is rotated inside the loop. */
function overlapTransformed(ref, probeXyz, probeType, rot, shift, constants, typed) {
  const { k, pre } = constants;
  const n = probeXyz.length / 3;
  const m = ref.xyz.length / 3;
  const r0 = rot[0]; const r1 = rot[1]; const r2 = rot[2];
  let total = 0;
  for (let i = 0; i < n; i += 1) {
    const px = probeXyz[3 * i];
    const py = probeXyz[3 * i + 1];
    const pz = probeXyz[3 * i + 2];
    const x = r0[0] * px + r0[1] * py + r0[2] * pz + shift[0];
    const y = r1[0] * px + r1[1] * py + r1[2] * pz + shift[1];
    const z = r2[0] * px + r2[1] * py + r2[2] * pz + shift[2];
    const t = typed ? probeType[i] : 0;
    for (let j = 0; j < m; j += 1) {
      if (typed && ref.type[j] !== t) continue;
      const dx = x - ref.xyz[3 * j];
      const dy = y - ref.xyz[3 * j + 1];
      const dz = z - ref.xyz[3 * j + 2];
      const d2 = dx * dx + dy * dy + dz * dz;
      if (k * d2 > 25) continue;
      total += pre * Math.exp(-k * d2);
    }
  }
  return total;
}

/**
 * Overlay one probe conformer on the prepared reference.
 *
 * optParam: 1 optimises shape only, 0 colour only, 0.5 both equally.
 * The search is two-phase, as in shape-it: a short run from each starting
 * orientation, then a longer refinement of the best one.
 */
function alignConformer(ref, heavyXyz, featureXyz, featureTypes, optParam = 0.5, maxEvals = 220) {
  const frame = inertialFrame(heavyXyz);
  const baseShape = applyFrame(heavyXyz, frame.axes, frame.centre);
  const baseColour = featureXyz.length
    ? applyFrame(Float64Array.from(featureXyz), frame.axes, frame.centre)
    : new Float64Array(0);
  const colourTypes = Int8Array.from(featureTypes || []);

  const probeShapeSelf = selfOverlap(makeSet(baseShape, []), SHAPE_C, false);
  const probeColourSelf = selfOverlap(makeSet(baseColour, colourTypes), COLOUR_C, true);
  const useColour = ref.vSelfColour > 0 && probeColourSelf > 0 && optParam < 1;

  const scores = (p) => {
    const rot = quatToMatrix([p[0], p[1], p[2], p[3]]);
    const shift = [p[4], p[5], p[6]];
    const vShape = overlapTransformed(ref.shape, baseShape, null, rot, shift, SHAPE_C, false);
    const tShape = vShape / (ref.vSelfShape + probeShapeSelf - vShape || 1);
    let vCol = 0;
    let tColour = 0;
    if (ref.vSelfColour > 0 && probeColourSelf > 0) {
      vCol = overlapTransformed(ref.colour, baseColour, colourTypes, rot, shift, COLOUR_C, true);
      tColour = vCol / (ref.vSelfColour + probeColourSelf - vCol || 1);
    }
    return { tShape, tColour, vShape, vCol, rot, shift };
  };
  /* The pose is optimised on raw overlap volumes, not on the Tanimotos, which
     is what RDKit does: colour volumes are small next to shape volumes, so a
     mid-range optParam nudges the pose rather than dominating it. Optimising
     weighted Tanimotos instead pulls poses far off RDKit's. */
  const objective = (p) => {
    const s = scores(p);
    return optParam * s.vShape + (1 - optParam) * (useColour ? s.vCol : 0);
  };

  const steps = [0.22, 0.22, 0.22, 0.22, 0.55, 0.55, 0.55];
  const coarse = Math.max(40, Math.round(maxEvals * 0.25));
  let best = null;
  FLIPS.forEach((flip) => {
    const res = nelderMead(objective, [...flip, 0, 0, 0], steps, coarse);
    if (!best || res.value > best.value) best = res;
  });
  const refined = nelderMead(objective, best.params, steps.map((v) => v * 0.5), maxEvals);
  if (refined.value > best.value) best = refined;

  const final = scores(best.params);
  return {
    shape: final.tShape,
    colour: final.tColour,
    objective: best.value,
    frame,
    rot: final.rot,
    shift: final.shift,
  };
}

/** Put a full coordinate array (all atoms, including H) into the pose found
 *  for its heavy atoms, expressed in the reference's original frame. */
function poseCoordinates(allXyz, probeFrame, rot, shift, refFrame) {
  const inProbeFrame = applyFrame(allXyz, probeFrame.axes, probeFrame.centre);
  const aligned = transform(inProbeFrame, rot, shift);
  // back out of the reference's inertial frame into its original coordinates
  const out = new Float64Array(aligned.length);
  const ax = refFrame.axes;
  for (let i = 0; i < aligned.length; i += 3) {
    const v = [aligned[i], aligned[i + 1], aligned[i + 2]];
    for (let p = 0; p < 3; p += 1) {
      out[i + p] = ax[0][p] * v[0] + ax[1][p] * v[1] + ax[2][p] * v[2] + refFrame.centre[p];
    }
  }
  return out;
}

const CONSTANTS = { P_GAUSS, R_SHAPE, A_SHAPE, A_COLOUR };

/* Classic-script export so both the page and a worker can use importScripts. */
globalThis.ShapeMath = {
  makeSet, selfOverlap, crossOverlap, centroid, translate, inertialFrame,
  applyFrame, transform, prepareReference, alignConformer, poseCoordinates,
  CONSTANTS, SHAPE_C, COLOUR_C,
};
