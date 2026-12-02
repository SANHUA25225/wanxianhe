(function () {
  var style = getComputedStyle(document.documentElement);
  var chartGrid = style.getPropertyValue('--chart-grid').trim() || style.getPropertyValue('--rule').trim();
  var chartAxis = style.getPropertyValue('--chart-axis').trim() || style.getPropertyValue('--muted').trim();
  var chartLabel = style.getPropertyValue('--chart-label').trim() || chartAxis;
  var chartSeries = [
    style.getPropertyValue('--chart-series-1').trim(),
    style.getPropertyValue('--chart-series-2').trim(),
    style.getPropertyValue('--chart-series-3').trim()
  ];

  var el = document.getElementById('chart-composition');
  if (!el || typeof echarts === 'undefined') return;
  var chart = echarts.init(el, null, { renderer: 'svg' });
  chart.setOption({
    color: chartSeries,
    animation: false,
    tooltip: { trigger: 'axis', appendToBody: true, valueFormatter: function (v) { return v + ' km²'; } },
    legend: { bottom: 0, textStyle: { color: chartLabel, fontSize: 12 } },
    grid: { left: 24, right: 56, top: 12, bottom: 56, containLabel: true },
    xAxis: {
      type: 'value',
      max: 900,
      axisLabel: { color: chartAxis, formatter: '{value} km²' },
      splitLine: { lineStyle: { color: chartGrid, opacity: 0.35 } }
    },
    yAxis: {
      type: 'category',
      data: ['烧录流域 B', '未烧录流域 A'],
      axisLine: { lineStyle: { color: chartGrid } },
      axisTick: { show: false },
      axisLabel: { color: chartAxis, fontSize: 13, fontWeight: 'bold' }
    },
    series: [
      {
        name: '共同区域 C（两方案一致）',
        type: 'bar',
        stack: 'total',
        data: [500.3, 500.3],
        itemStyle: { borderRadius: [0, 0, 0, 0] },
        label: { show: true, color: '#fff', fontSize: 11, formatter: function (p) { return p.value > 120 ? p.value : ''; } }
      },
      {
        name: '南侧伪汇入区 AO（烧录剔除 −396.6）',
        type: 'bar',
        stack: 'total',
        data: [0, 396.6],
        itemStyle: { borderRadius: [0, 4, 4, 0] },
        label: { show: true, color: '#fff', fontSize: 11, formatter: function (p) { return p.value > 120 ? p.value : ''; } }
      },
      {
        name: '长乡河流域 BO（烧录补回 +198.2）',
        type: 'bar',
        stack: 'total',
        data: [198.2, 0],
        itemStyle: { borderRadius: [0, 4, 4, 0] },
        label: { show: true, color: '#fff', fontSize: 11, formatter: function (p) { return p.value > 120 ? p.value : ''; } }
      }
    ]
  });
  window.addEventListener('resize', function () { chart.resize(); });
})();
