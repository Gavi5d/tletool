let chartInstance = null;

const PARAM_LABELS = {
  a:          ['Semi-major axis a', 'km'],
  e:          ['Eccentricity e', ''],
  i:          ['Inclination i', '°'],
  Om:         ['RAAN Ω', '°'],
  w:          ['Arg. of Perigee ω', '°'],
  nu:         ['True Anomaly ν', '°'],
  perigeeAlt: ['Perigee Altitude', 'km'],
  apogeeAlt:  ['Apogee Altitude', 'km'],
  lanLon:     ['LAN Longitude', '°']
};

const DIST_PARAMS = ['a', 'perigeeAlt', 'apogeeAlt'];
const ANGLE_PARAMS = ['i', 'Om', 'w', 'nu', 'lanLon', 'e'];

const COLORS = ['#e74c3c', '#3498db', '#2ecc71', '#f39c12', '#9b59b6', '#1abc9c', '#e67e22', '#1abc9c', '#e91e63'];

function createOrbitChart(canvasId, series, paramIds) {
  if (chartInstance) {
    chartInstance.destroy();
    chartInstance = null;
  }

  const canvas = document.getElementById(canvasId);
  if (!canvas) return;

  // Pick y-axes: angles on right, distances on left
  const hasAngle = paramIds.some(p => ANGLE_PARAMS.includes(p));
  const hasDist = paramIds.some(p => DIST_PARAMS.includes(p));

  const datasets = paramIds.map((p, idx) => {
    const data = series.map(s => ({ x: s.label, y: s[p] }));
    return {
      label: PARAM_LABELS[p][0],
      data: data,
      borderColor: COLORS[idx % COLORS.length],
      backgroundColor: COLORS[idx % COLORS.length] + '20',
      yAxisID: DIST_PARAMS.includes(p) ? 'yDist' : 'yAngle',
      tension: 0.1,
      pointRadius: 0,
      pointHoverRadius: 5
    };
  });

  const scales = { x: { title: { display: true, text: '历元' } } };
  if (hasDist) {
    scales.yDist = {
      type: 'linear',
      display: true,
      position: 'left',
      title: { display: true, text: '距离 (km)' }
    };
  }
  if (hasAngle) {
    scales.yAngle = {
      type: 'linear',
      display: true,
      position: hasDist ? 'right' : 'left',
      title: { display: true, text: '角度 (°)' },
      grid: { drawOnChartArea: !hasDist }
    };
  }

  chartInstance = new Chart(canvas, {
    type: 'line',
    data: { datasets },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      scales: scales,
      plugins: {
        legend: { position: 'bottom' },
        tooltip: {
          callbacks: {
            label: function (ctx) {
              const p = paramIds[ctx.datasetIndex];
              const unit = PARAM_LABELS[p][1];
              return PARAM_LABELS[p][0] + ': ' + ctx.parsed.y.toFixed(4) + (unit ? ' ' + unit : '');
            }
          }
        }
      }
    }
  });
}
