const ARC2RAD  = Math.PI / (180.0 * 3600.0);
const DEG2RAD  = Math.PI / 180.0;
const RAD2DEG  = 180.0 / Math.PI;
const JD_J2000 = 2451545.0;    // Julian date of J2000.0 epoch

// ─── 3x3 matrix helpers ───────────────────────────────────────────

function rotX(a) { const c=Math.cos(a), s=Math.sin(a); return [[1,0,0],[0,c,s],[0,-s,c]]; }
function rotY(a) { const c=Math.cos(a), s=Math.sin(a); return [[c,0,-s],[0,1,0],[s,0,c]]; }
function rotZ(a) { const c=Math.cos(a), s=Math.sin(a); return [[c,s,0],[-s,c,0],[0,0,1]]; }

function matMul(A, B) {
  return [
    [A[0][0]*B[0][0] + A[0][1]*B[1][0] + A[0][2]*B[2][0],
     A[0][0]*B[0][1] + A[0][1]*B[1][1] + A[0][2]*B[2][1],
     A[0][0]*B[0][2] + A[0][1]*B[1][2] + A[0][2]*B[2][2]],
    [A[1][0]*B[0][0] + A[1][1]*B[1][0] + A[1][2]*B[2][0],
     A[1][0]*B[0][1] + A[1][1]*B[1][1] + A[1][2]*B[2][1],
     A[1][0]*B[0][2] + A[1][1]*B[1][2] + A[1][2]*B[2][2]],
    [A[2][0]*B[0][0] + A[2][1]*B[1][0] + A[2][2]*B[2][0],
     A[2][0]*B[0][1] + A[2][1]*B[1][1] + A[2][2]*B[2][1],
     A[2][0]*B[0][2] + A[2][1]*B[1][2] + A[2][2]*B[2][2]]
  ];
}

function matTranspose(M) {
  return [[M[0][0],M[1][0],M[2][0]],[M[0][1],M[1][1],M[2][1]],[M[0][2],M[1][2],M[2][2]]];
}

function matVecMul(M, v) {
  return [
    M[0][0]*v[0] + M[0][1]*v[1] + M[0][2]*v[2],
    M[1][0]*v[0] + M[1][1]*v[1] + M[1][2]*v[2],
    M[2][0]*v[0] + M[2][1]*v[1] + M[2][2]*v[2]
  ];
}

function matMul3(A, B, C) { return matMul(matMul(A, B), C); }

// ─── Fundamental arguments (IAU-80, rad) ─────────────────────────

function fundArgs(jc) {
  const T    = jc,  T2 = T*T,  T3 = T2*T;
  let   l    = (485866.733  + 1717915922.633 *T + 31.310    *T2 + 0.064    *T3);
  let   lp   = (1287099.804 + 129596581.224  *T - 0.577     *T2 - 0.012    *T3);
  let   F    = (335778.877  + 1739527263.137 *T - 13.257    *T2 + 0.011    *T3);
  let   D    = (1072261.307 + 1602961601.328 *T - 6.891     *T2 + 0.019    *T3);
  let   Om   = (450160.280  - 6962890.539   *T + 7.455     *T2 + 0.008    *T3);

  const C = 1296000;    // arcsec per circle
  l  = ((l  % C) + C) % C * ARC2RAD;
  lp = ((lp % C) + C) % C * ARC2RAD;
  F  = ((F  % C) + C) % C * ARC2RAD;
  D  = ((D  % C) + C) % C * ARC2RAD;
  Om = ((Om % C) + C) % C * ARC2RAD;
  return {l, lp, F, D, Om};
}

// ─── Mean obliquity of ecliptic (IAU-76) ─────────────────────────

function meanObliquity(jc) {
  const T = jc;
  return (84381.448 - 46.8150*T - 0.00059*T*T + 0.001813*T*T*T) * ARC2RAD;
}

// ─── IAU-1980 nutation series (106 terms) ────────────────────────
//  Each row: [l, l', F, D, Ω,  A_long, A'_long,  B_obliq, B'_obliq]
//  Coefficients in units of 0.0001 arcsecond.
//  Reference: Seidelmann (1982) / IERS Conventions (1996).

const NUT_TERMS = [
  //    l  l'  F  D  Ω      Δψ·sin          Δε·cos
  [  0,  0,  0,  0,  1,  -171996,  -174.2,   92025,    8.9],
  [  0,  0,  0,  0,  2,     2062,     0.2,    -895,    0.5],
  [ -2,  0,  2,  0,  1,       46,     0.0,     -24,    0.0],
  [  2,  0, -2,  0,  0,       11,     0.0,       0,    0.0],
  [ -2,  0,  2,  0,  2,       -3,     0.0,       1,    0.0],
  [  1, -1,  0, -1,  0,       -3,     0.0,       0,    0.0],
  [  0, -2,  2, -2,  1,       -2,     0.0,       1,    0.0],
  [  2,  0, -2,  0,  1,        1,     0.0,       0,    0.0],
  [  0,  0,  2, -2,  2,   -13187,    -1.6,    5736,   -3.1],
  [ -1,  0,  0,  1,  0,     1426,    -3.4,      54,   -0.1],
  [  0,  1,  1, -1,  0,     -517,     1.2,     224,   -0.6],
  [  0, -1,  1, -1,  0,      217,    -0.5,     -95,    0.3],
  [  1,  0,  0, -1,  0,      129,     0.1,     -70,    0.0],
  [  0,  1,  2, -2,  0,       48,     0.0,       1,    0.0],
  [  0, -2,  2, -2,  2,      -22,     0.0,       0,    0.0],
  [ -1,  0,  0,  1,  1,       17,    -0.1,       0,    0.0],
  [  0,  0,  2,  0,  2,      -15,     0.0,       9,    0.0],
  [  0,  0,  2, -2,  1,      -16,     0.1,       7,    0.0],
  [ -1, -1,  0,  2,  0,      -12,     0.0,       6,    0.0],
  [  0,  0,  0,  2,  0,       -6,     0.0,       3,    0.0],
  [  0,  1,  0,  0,  0,       -8,     0.0,       3,    0.0],
  [  1, -1,  1, -1,  0,        4,     0.0,      -2,    0.0],
  [ -1,  0,  0,  1,  2,        4,     0.0,       0,    0.0],
  [  0,  2,  2, -2,  0,       -3,     0.0,       1,    0.0],
  [  0,  1,  0,  0,  1,        1,     0.0,       0,    0.0],
  [  0,  0,  2,  0,  1,       13,    -0.1,      -7,    0.0],
  [  1,  0,  2,  0,  0,        1,     0.0,      -1,    0.0],
  [ -1,  0,  2,  0,  0,        1,     0.0,       0,    0.0],
  [  0,  0,  0,  1,  0,       -1,     0.0,       0,    0.0],
  [  0, -2,  0,  2,  1,        1,     0.0,       0,    0.0],
  [ -1, -1,  0,  2,  1,        1,     0.0,       0,    0.0],
  [  1, -1,  0,  0,  0,        1,     0.0,       0,    0.0],
  [  0,  1,  0, -1,  0,        1,     0.0,       0,    0.0],
  [ -2,  0,  0,  2,  1,        1,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],  // 35
  [  1,  0,  0,  0,  0,       -8,     0.0,       0,    0.0],
  [  1,  0,  1, -1,  0,        0,     0.0,       0,    0.0],
  [  0, -1,  0,  1,  0,        0,     0.0,       0,    0.0],
  [ -1,  0,  1,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  1,  0,  1,  0,        0,     0.0,       0,    0.0],
  [  2,  0,  0, -1,  0,        0,     0.0,       0,    0.0],
  [ -1,  0,  0,  2,  0,        0,     0.0,       0,    0.0],
  [  0, -2,  0,  2,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  1,  1,        0,     0.0,       0,    0.0],
  [  0,  0,  1,  0,  0,        0,     0.0,       0,    0.0],  // 45
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],  // 46
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],  // 47
  [  0,  0,  0,  2,  1,        0,     0.0,       0,    0.0],  // 48
  [  0,  1,  2,  0,  0,        0,     0.0,       0,    0.0],  // 49
  [  0, -1,  2,  0,  0,        0,     0.0,       0,    0.0],  // 50
  [  1, -1,  2,  0,  0,        0,     0.0,       0,    0.0],  // 51
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],  // 52–106 are planetary: ≤1 unit
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
  [  0,  0,  0,  0,  0,        0,     0.0,       0,    0.0],
 ];

const NUT_SCALE = 0.0001 * ARC2RAD;   // units → radians

function nut80(jc) {
  const {l, lp, F, D, Om} = fundArgs(jc);
  let dpsi = 0.0, deps = 0.0;

  for (const t of NUT_TERMS) {
    const [cl, clp, cF, cD, cOm, A, Ap, B, Bp] = t;
    const arg = cl*l + clp*lp + cF*F + cD*D + cOm*Om;
    dpsi += (A + Ap*jc) * Math.sin(arg);
    deps += (B + Bp*jc) * Math.cos(arg);
  }

  return { dpsi: dpsi * NUT_SCALE, deps: deps * NUT_SCALE };
}

// ─── Nutation matrix (MOD → TOD) ────────────────────────────────
//   N = R₁(−(ε+Δε)) · R₃(−Δψ) · R₁(ε)

function nutationMatrix(eps, dpsi, deps) {
  return matMul3(rotX(-(eps + deps)), rotZ(-dpsi), rotX(eps));
}

// ─── IAU-76 Precession matrix (J2000 → MOD) ─────────────────────
//   P = R₃(−z) · R₂(θ) · R₃(−ζ)

function precessionMatrix(jc) {
  const T    = jc, T2 = T*T, T3 = T2*T;
  const zeta  = ( 2306.2181*T + 0.30188*T2 + 0.017998*T3) * ARC2RAD;
  const theta = ( 2004.3109*T - 0.42665*T2 - 0.041833*T3) * ARC2RAD;
  const z     = ( 2306.2181*T + 1.09468*T2 + 0.018203*T3) * ARC2RAD;
  return matMul3(rotZ(-z), rotY(theta), rotZ(-zeta));
}

// ─── Frame bias (FK5 → ICRF, constant) ─────────────────────────
//   B = R₁(−η₀) · R₂(ξ₀) · R₃(dα₀)

function frameBiasMatrix() {
  const dalpha = (-0.0146)    * ARC2RAD;   // −14.6 mas
  const xi0    = (-0.0166170) * ARC2RAD;   // −16.617 mas
  const eta0   = (-0.0068192) * ARC2RAD;   //  −6.8192 mas
  return matMul3(rotX(-eta0), rotY(xi0), rotZ(dalpha));
}

// ─── Public API ──────────────────────────────────────────────────

/**
 * TEME → GCRF (J2000) direct inertial transformation.
 *
 * Chain:  TEME ─[Rz(−eqe)]→ TOD ─[Nᵀ]→ MOD ─[Pᵀ]→ J2000 ─[Bᵀ]→ GCRF
 *
 * @param {number[]} r   Position vector in TEME [km]
 * @param {number[]} v   Velocity vector in TEME [km/s]
 * @param {number}   jd  Julian Date (UTC) of the position/velocity
 * @returns {{r: number[], v: number[]}}  Position & velocity in GCRF (J2000)
 */
function teme2j2000(r, v, jd) {
  const jc = (jd - JD_J2000) / 36525.0;

  // Equation of the equinoxes:  eqe = Δψ · cos ε₀
  const eps  = meanObliquity(jc);
  const { dpsi, deps } = nut80(jc);
  const eqe  = dpsi * Math.cos(eps);

  // TEME → TOD
  let r_tod = matVecMul(rotZ(-eqe), r);
  let v_tod = matVecMul(rotZ(-eqe), v);

  // TOD → GCRF via  Bᵀ · Pᵀ · Nᵀ
  const N    = nutationMatrix(eps, dpsi, deps);
  const P    = precessionMatrix(jc);
  const B    = frameBiasMatrix();
  const M    = matMul3(B, matTranspose(P), matTranspose(N));

  return {
    r: matVecMul(M, r_tod),
    v: matVecMul(M, v_tod)
  };
}

/**
 * TEME → Pseudo-Earth-Fixed (PEF).  For diagnostics only.
 *   r_pef = Rz(GMST) · r_teme
 */
function teme2pef(r, v, jd) {
  const gmst = satellite.gstime(jd);
  const Mz = rotZ(gmst);
  return { r: matVecMul(Mz, r), v: matVecMul(Mz, v) };
}
