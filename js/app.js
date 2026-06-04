const DEFAULT_SINGLE_TLE = `ISS (ZARYA)
1 25544U 98067A   24130.54847222  .00016717  00000+0  30475-3 0  9991
2 25544  51.6430 206.8869 0005882  97.5915 262.5232 15.49444625453669`;

const DEFAULT_MULTI_TLES = `ISS (ZARYA)
1 25544U 98067A   24130.54847222  .00016717  00000+0  30475-3 0  9991
2 25544  51.6430 206.8869 0005882  97.5915 262.5232 15.49444625453669

ISS (ZARYA) -15d
1 25544U 98067A   24115.54847222  .00016717  00000+0  30475-3 0  9998
2 25544  51.6430 201.5000 0005882  97.5915 262.5232 15.49444625453669

ISS (ZARYA) -30d
1 25544U 98067A   24100.54847222  .00016717  00000+0  30475-3 0  9995
2 25544  51.6430 196.0000 0005882  97.5915 262.5232 15.49444625453669`;

const R_EARTH = 6378.135;

let multiSeries = [];

// ---- TLE Entry ----
class TLEEntry {
  constructor(name, line1, line2) {
    this.name = name.trim();
    this.line1 = line1.trim();
    this.line2 = line2.trim();
    this.satrec = null;
  }
  init() {
    try {
      this.satrec = satellite.twoline2satrec(this.line1, this.line2);
      return true;
    } catch (e) {
      return false;
    }
  }
  get epochJD() {
    if (!this.satrec) return null;
    return satellite.jday(
      this.satrec.epochyr < 57 ? this.satrec.epochyr + 2000 : this.satrec.epochyr + 1900,
      1, 1, 0, 0, 0
    ) + this.satrec.epochdays - 1;
  }
}

// ---- Parse ----
function parseSingleTLE(text) {
  const normalized = text.replace(/\r\n/g, '\n').replace(/\r/g, '\n');
  const lines = normalized.split('\n').filter(l => l.length > 0);
  if (lines.length < 2) return null;

  let name, line1, line2;
  if (lines.length >= 3 && lines[1].startsWith('1 ') && lines[2].startsWith('2 ')) {
    name = lines[0];
    line1 = lines[1];
    line2 = lines[2];
  } else if (lines.length >= 2 && lines[0].startsWith('1 ') && lines[1].startsWith('2 ')) {
    name = 'UNKNOWN';
    line1 = lines[0];
    line2 = lines[1];
  } else {
    return null;
  }

  return { name, line1, line2 };
}

function parseMultiTLEs(text) {
  const normalized = text.replace(/\r\n/g, '\n').replace(/\r/g, '\n');

  // Method 1: blank-line separated blocks (with optional name lines)
  const blocks = normalized.split(/\n\n+/).map(b => b.trim()).filter(b => b.length > 0);
  const byBlocks = blocks.map(parseSingleTLE).filter(r => r !== null);
  if (byBlocks.length >= 2) return byBlocks;

  // Method 2: consecutive "1 "/"2 " line pairs (no names, no blank lines)
  const lines = normalized.split('\n').map(l => l.trim()).filter(l => l.length > 0);
  const byPairs = [];
  for (let i = 0; i < lines.length - 1; i++) {
    if (lines[i].startsWith('1 ') && lines[i + 1].startsWith('2 ')) {
      byPairs.push({ name: 'UNKNOWN', line1: lines[i], line2: lines[i + 1] });
      i++;
    }
  }

  return byPairs.length >= byBlocks.length ? byPairs : byBlocks;
}

// ---- Analysis ----
function analyzeEntry(name, line1, line2) {
  const entry = new TLEEntry(name, line1, line2);
  if (!entry.init()) return { error: 'TLE parse failed — check format' };

  const { position, velocity } = satellite.sgp4(entry.satrec, 0);
  if (typeof position === 'string') return { error: 'SGP4 error: ' + position };

  const r_teme = [position.x, position.y, position.z];
  const v_teme = [velocity.x, velocity.y, velocity.z];
  const epochStr = fmtEpoch(entry.epochJD);

  let j2000 = null, kepler = null, seriesPoint = null, extra = null, keplerTEME = null;
  try {
    keplerTEME = pvToKepler(r_teme, v_teme);
  } catch (e) {
    console.error('TEME Kepler error:', e);
  }

  try {
    j2000 = teme2j2000(r_teme, v_teme, entry.epochJD);
    if (j2000) {
      kepler = pvToKepler(j2000.r, j2000.v);
    }
  } catch (e) {
    console.error('J2000/Kepler conversion error:', e);
  }

  if (keplerTEME && Number.isFinite(keplerTEME.a) && keplerTEME.a > 0) {
    const a = keplerTEME.a;
    const ec = keplerTEME.e;
    const perigee  = a * (1 - ec);
    const apogee   = a * (1 + ec);
    const periodSec = 2 * Math.PI * Math.sqrt(Math.pow(a, 3) / MU);
    const periodMin = periodSec / 60;

    const toRad = Math.PI / 180;
    const n = Math.sqrt(MU / Math.pow(a, 3));

    const nu0  = keplerTEME.nu * toRad;
    const cosE0 = (ec + Math.cos(nu0)) / (1 + ec * Math.cos(nu0));
    const sinE0 = Math.sin(nu0) * Math.sqrt(1 - ec*ec) / (1 + ec * Math.cos(nu0));
    const E0  = Math.atan2(sinE0, cosE0);
    const M0  = E0 - ec * Math.sin(E0);

    const wTEME = keplerTEME.w * toRad;
    let nuAN = (2*Math.PI - wTEME) % (2*Math.PI);
    if (nuAN < 0) nuAN += 2*Math.PI;
    const cosEAN = (ec + Math.cos(nuAN)) / (1 + ec * Math.cos(nuAN));
    const sinEAN = Math.sin(nuAN) * Math.sqrt(1 - ec*ec) / (1 + ec * Math.cos(nuAN));
    const EAN  = Math.atan2(sinEAN, cosEAN);
    const MAN  = EAN - ec * Math.sin(EAN);

    let dM = MAN - M0;
    while (dM < 0) dM += 2*Math.PI;

    const dtSec = dM / n;
    const jdAN = entry.epochJD + dtSec / 86400;
    const gmstAN = satellite.gstime(jdAN);

    let lanLon = (keplerTEME.Om - gmstAN * 180 / Math.PI) % 360;
    if (lanLon > 180) lanLon -= 360;
    if (lanLon < -180) lanLon += 360;

    extra = {
      perigeeAlt: (perigee - R_EARTH).toFixed(2),
      apogeeAlt:  (apogee - R_EARTH).toFixed(2),
      earthRadius: R_EARTH,
      periodMin: periodMin.toFixed(2),
      lanLon: lanLon.toFixed(4)
    };
  }

  if (kepler) {
    seriesPoint = {
      label: epochStr.slice(0, 10),
      date: entry.epochJD,
      a: kepler.a,
      e: kepler.e,
      i: kepler.i,
      Om: kepler.Om,
      w: kepler.w,
      nu: kepler.nu,
      perigeeAlt: extra ? parseFloat(extra.perigeeAlt) : null,
      apogeeAlt:  extra ? parseFloat(extra.apogeeAlt)  : null,
      lanLon:     extra ? parseFloat(extra.lanLon)     : null
    };
  }

  return {
    name: entry.name,
    epochStr,
    r_teme,
    v_teme,
    j2000,
    kepler,
    extra,
    seriesPoint
  };
}

function buildResultHTML(result) {
  let html = `<div class="result-block"><h3>Epoch</h3><p>${escHtml(result.epochStr)}</p></div>`;

  html += `<div class="result-block"><h3>TEME</h3>
    <table>
      <tr><td>X</td><td>${result.r_teme[0].toFixed(4)} km</td><td>Vx</td><td>${result.v_teme[0].toFixed(6)} km/s</td></tr>
      <tr><td>Y</td><td>${result.r_teme[1].toFixed(4)} km</td><td>Vy</td><td>${result.v_teme[1].toFixed(6)} km/s</td></tr>
      <tr><td>Z</td><td>${result.r_teme[2].toFixed(4)} km</td><td>Vz</td><td>${result.v_teme[2].toFixed(6)} km/s</td></tr>
    </table></div>`;

  if (result.j2000) {
    html += `<div class="result-block"><h3>J2000</h3>
      <table>
        <tr><td>X</td><td>${result.j2000.r[0].toFixed(4)} km</td><td>Vx</td><td>${result.j2000.v[0].toFixed(6)} km/s</td></tr>
        <tr><td>Y</td><td>${result.j2000.r[1].toFixed(4)} km</td><td>Vy</td><td>${result.j2000.v[1].toFixed(6)} km/s</td></tr>
        <tr><td>Z</td><td>${result.j2000.r[2].toFixed(4)} km</td><td>Vz</td><td>${result.j2000.v[2].toFixed(6)} km/s</td></tr>
      </table></div>`;
  }

  if (result.kepler) {
    html += `<div class="result-block"><h3>Keplerian Elements (J2000)</h3>
      <table>
        <tr><td>Semi-major axis a</td><td>${Number.isFinite(result.kepler.a) ? result.kepler.a.toFixed(4) + ' km' : '— (parabolic/hyperbolic)'}</td></tr>
        <tr><td>Eccentricity e</td><td>${result.kepler.e.toFixed(6)}</td></tr>
        <tr><td>Inclination i</td><td>${result.kepler.i.toFixed(4)}&deg;</td></tr>
        <tr><td>RAAN &Omega;</td><td>${result.kepler.Om.toFixed(4)}&deg;</td></tr>
        <tr><td>Arg. of Perigee &omega;</td><td>${result.kepler.w.toFixed(4)}&deg;</td></tr>
        <tr><td>True Anomaly &nu;</td><td>${result.kepler.nu.toFixed(4)}&deg;</td></tr>
      </table></div>`;
  }

  if (result.extra) {
    html += `<div class="result-block"><h3>Derived Parameters</h3>
      <table>
        <tr><td>Perigee Altitude</td><td>${result.extra.perigeeAlt} km</td></tr>
        <tr><td>Apogee Altitude</td><td>${result.extra.apogeeAlt} km</td></tr>
        <tr><td>Earth Radius (ref)</td><td>${result.extra.earthRadius} km</td></tr>
        <tr><td>Orbital Period</td><td>${result.extra.periodMin} min</td></tr>
        <tr><td>LAN Geog. Longitude</td><td>${Math.abs(result.extra.lanLon).toFixed(4)}&deg;${result.extra.lanLon >= 0 ? 'E' : 'W'}</td></tr>
      </table></div>`;
  }

  return html;
}

// ---- Helpers ----
function fmtEpoch(jd) {
  if (!jd) return '—';
  const d = new Date((jd - 2440587.5) * 86400000);
  return d.toISOString().slice(0, 19).replace('T', ' ');
}

function escHtml(s) {
  const el = document.createElement('span');
  el.textContent = s;
  return el.innerHTML;
}

function showMsg(elId, ok, text) {
  const el = document.getElementById(elId);
  el.textContent = text;
  el.className = 'msg ' + (ok ? 'msg-ok' : 'msg-err');
}

// ---- Single TLE ----
function handleSingleAnalyze() {
  const text = document.getElementById('singleInput').value.trim();
  if (!text) {
    showMsg('singleMsg', false, 'Please paste a TLE');
    return;
  }
  const parsed = parseSingleTLE(text);
  if (!parsed) {
    showMsg('singleMsg', false, 'Invalid TLE format — lines must start with "1 " and "2 "');
    return;
  }

  const result = analyzeEntry(parsed.name, parsed.line1, parsed.line2);
  if (result.error) {
    showMsg('singleMsg', false, result.error);
    document.getElementById('singleResult').innerHTML = '<p class="placeholder">Paste a TLE and click Analyze to view results</p>';
    return;
  }

  showMsg('singleMsg', true, 'Analyzed: ' + result.name);
  document.getElementById('singleResult').innerHTML = buildResultHTML(result);
}

// ---- Multi TLE ----
function handleMultiAnalyze() {
  const text = document.getElementById('multiInput').value.trim();
  if (!text) {
    showMsg('multiMsg', false, 'Please paste TLEs');
    return;
  }

  const parsed = parseMultiTLEs(text);
  if (parsed.length === 0) {
    showMsg('multiMsg', false, 'No valid TLEs found');
    return;
  }
  if (parsed.length < 2) {
    showMsg('multiMsg', false, 'At least 2 TLEs needed for trend analysis');
    return;
  }

  const results = parsed.map(p => analyzeEntry(p.name, p.line1, p.line2));
  const valid = results.filter(r => !r.error && r.seriesPoint);

  if (valid.length < 2) {
    showMsg('multiMsg', false, 'At least 2 valid TLEs with J2000 conversion needed');
    return;
  }

  valid.sort((a, b) => a.seriesPoint.date - b.seriesPoint.date);

  const latest = valid[valid.length - 1];
  document.getElementById('multiLatestBody').innerHTML = buildResultHTML(latest);
  document.getElementById('multiLatestResult').style.display = 'block';

  multiSeries = valid.map(r => r.seriesPoint);
  document.getElementById('multiChartArea').style.display = 'block';
  renderChart();

  showMsg('multiMsg', true, `Parsed ${parsed.length} TLEs · ${valid.length} valid · ${parsed.length - valid.length} skipped`);
}

function renderChart() {
  const checkedParams = Array.from(document.querySelectorAll('#multiChartArea .chart-param:checked'))
    .map(cb => cb.value);
  if (checkedParams.length === 0 || multiSeries.length < 2) return;

  createOrbitChart('trendChart', multiSeries, checkedParams);
}

// ---- Demo loaders ----
function loadSingleDemo() {
  document.getElementById('singleInput').value = DEFAULT_SINGLE_TLE;
  showMsg('singleMsg', true, 'Demo TLE loaded');
}

function loadMultiDemo() {
  document.getElementById('multiInput').value = DEFAULT_MULTI_TLES;
  showMsg('multiMsg', true, 'Demo TLEs loaded');
}

// ---- Init ----
function init() {
  document.getElementById('btnSingleAnalyze').addEventListener('click', handleSingleAnalyze);
  document.getElementById('btnSingleDemo').addEventListener('click', loadSingleDemo);
  document.getElementById('btnMultiAnalyze').addEventListener('click', handleMultiAnalyze);
  document.getElementById('btnMultiDemo').addEventListener('click', loadMultiDemo);

  document.querySelectorAll('#multiChartArea .chart-param').forEach(cb => {
    cb.addEventListener('change', renderChart);
  });
}

if (document.readyState === 'loading') {
  document.addEventListener('DOMContentLoaded', init);
} else {
  init();
}
