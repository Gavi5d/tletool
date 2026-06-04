const MU = 398600.4418; // Earth gravitational param (km^3/s^2)

function clamp(v, lo, hi) { return v < lo ? lo : v > hi ? hi : v; }

function vecMag(v) {
  return Math.sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
}

function vecDot(a, b) {
  return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

function vecCross(a, b) {
  return [
    a[1]*b[2] - a[2]*b[1],
    a[2]*b[0] - a[0]*b[2],
    a[0]*b[1] - a[1]*b[0]
  ];
}

function pvToKepler(r, v) {
  const rMag = vecMag(r);
  const vMag = vecMag(v);
  if (rMag === 0) return null;

  // Angular momentum vector
  const h = vecCross(r, v);
  const hMag = vecMag(h);
  if (hMag === 0) return null;

  // Node vector (K = [0, 0, 1])
  const K = [0, 0, 1];
  const n = vecCross(K, h);
  const nMag = vecMag(n);

  // Eccentricity vector
  const rUnit = [r[0]/rMag, r[1]/rMag, r[2]/rMag];
  const vCrossH = vecCross(v, h);
  const eVec = [
    vCrossH[0]/MU - rUnit[0],
    vCrossH[1]/MU - rUnit[1],
    vCrossH[2]/MU - rUnit[2]
  ];
  let e = vecMag(eVec);
  const eUnit = e > 1e-12 ? [eVec[0]/e, eVec[1]/e, eVec[2]/e] : [1, 0, 0];

  // Semi-parameter and semi-major axis
  const p = hMag * hMag / MU;
  let a = Math.abs(e - 1.0) < 1e-12 ? Infinity : p / (1 - e*e);

  // Inclination
  let i = Math.acos(clamp(h[2] / hMag, -1, 1));

  // RAAN
  let Om = 0;
  if (nMag > 1e-12) {
    Om = Math.acos(clamp(n[0] / nMag, -1, 1));
    if (n[1] < 0) Om = 2*Math.PI - Om;
  }

  // Argument of perigee
  let w = 0;
  if (nMag > 1e-12 && e > 1e-12) {
    w = Math.acos(clamp(vecDot(n, eVec) / (nMag * e), -1, 1));
    if (eVec[2] < 0) w = 2*Math.PI - w;
  }

  // True anomaly
  let nu = 0;
  if (e > 1e-12) {
    nu = Math.acos(clamp(vecDot(eVec, r) / (e * rMag), -1, 1));
    if (vecDot(r, v) < 0) nu = 2*Math.PI - nu;
  } else {
    if (nMag > 1e-12) {
      nu = Math.acos(clamp(vecDot(n, r) / (nMag * rMag), -1, 1));
      if (r[2] < 0) nu = 2*Math.PI - nu;
    } else {
      nu = Math.acos(clamp(r[0] / rMag, -1, 1));
      if (r[1] < 0) nu = 2*Math.PI - nu;
    }
  }

  return {
    a: a,               // Semi-major axis (km)
    e: e,               // Eccentricity
    i: i * RAD2DEG,     // Inclination (deg)
    Om: Om * RAD2DEG,   // RAAN (deg)
    w: w * RAD2DEG,     // Argument of perigee (deg)
    nu: nu * RAD2DEG,   // True anomaly (deg)
    p: p                // Semi-latus rectum (km)
  };
}
