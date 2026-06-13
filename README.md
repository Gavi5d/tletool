# TLETool

TLE Orbit Calculator — 纯前端卫星轨道分析工具。输入 TLE 双行根数，即时计算 TEME/J2000 坐标、开普勒六根数及衍生参数，支持多 TLE 趋势图分析。

## 功能

### 单 TLE 分析
- 粘贴或从 `.txt` 文件导入 TLE（2 行或 3 行格式）
- SGP4 轨道预报：TEME 位置/速度
- TEME → J2000 坐标转换
- TEME 坐标系下开普勒轨道六根数（a, e, i, Ω, ω, ν）
- J2000 坐标系下开普勒轨道六根数
- 衍生参数：近地点/远地点高度、轨道周期、升交点地理经度
- 子 Tab 展示：TEME / J2000 / Derived Parameters
- 文件导入支持多卫星搜索选择（按名称或 NORAD 编号过滤）

### 多 TLE 分析
- 粘贴或从 `.txt` 文件导入多条 TLE（仅限同一卫星）
- 最新 TLE 完整分析结果
- 轨道要素趋势图（Chart.js，支持勾选切换参数）：
  - 半长轴、偏心率、倾角、升交点赤经、近地点幅角
  - 真近点角、近地点高度、远地点高度、升交点经度
- Epoch 时间戳精确至毫秒（UTC）

## 项目结构

```
TLETool/
├── index.html              # 主页面
├── css/
│   └── styles.css          # 全局样式（Tab / 子 Tab / Combo Box / 图表 / 响应式）
├── js/
│   ├── app.js              # 主逻辑：解析、分析、渲染、Tab 切换、文件导入
│   ├── coords.js           # TEME ↔ J2000 坐标转换
│   ├── kepler.js           # 位置/速度 → 开普勒六根数
│   └── chartlib.js         # 多 TLE 趋势图（Chart.js）
├── vendor/
│   ├── satellite.min.js    # SGP4 轨道预报库
│   └── chart.min.js        # Chart.js 图表库
├── tests/                  # Playwright 端到端测试（77 个用例）
│   ├── helpers.js          # 测试辅助函数
│   ├── single-analysis.spec.js
│   ├── multi-analysis.spec.js
│   ├── tle-parsing.spec.js
│   ├── edge-cases.spec.js
│   └── ui-basics.spec.js
├── playwright.config.js    # Playwright 配置（Chromium）
├── package.json
└── .gitignore
```

## 使用方法

### 直接运行
纯静态网页，无需构建工具或后端服务。用浏览器直接打开 `index.html` 即可。

```
# 克隆仓库
git clone git@github.com:Gavi5d/tletool.git

# 用浏览器打开
start index.html        # Windows
open index.html         # macOS
xdg-open index.html     # Linux
```

### 单 TLE 分析
1. 在 **Single TLE** 面板粘贴 TLE 数据（2 或 3 行），点击 **Analyze**
2. 或点击 **Import from File** 从 `.txt` 文件导入
3. 结果按 Tab 展示：TEME 坐标/六根数、J2000 坐标/六根数、衍生参数

### 多 TLE 分析
1. 在 **Multi TLE** 面板粘贴多条 TLE（空行分隔），点击 **Analyze All**
2. 或点击 **Import from File** 导入（仅限同一卫星）
3. 查看最新 TLE 完整分析 + 轨道要素趋势图

## TLE 格式

支持标准 2 行或 3 行格式：

```
ISS (ZARYA)
1 25544U 98067A   24130.54847222  .00016717  00000+0  30475-3 0  9991
2 25544  51.6430 206.8869 0005882  97.5915 262.5232 15.49444625453669
```

第 1 行为卫星名称（可选），第 2-3 行为标准 TLE 双行根数。

## 技术实现

| 模块 | 说明 |
|---|---|
| SGP4 传播 | [satellite.js](https://github.com/shashwatak/satellite-js) 库，零时刻传播获取位置/速度 |
| 坐标转换 | TEME → J2000，基于 IAU-1976/FK5 岁差-章动模型 |
| 开普勒六根数 | 从位置/速度矢量计算，含椭圆/近圆/双曲线退化处理 |
| 衍生参数 | 近地点/远地点高度、开普勒周期、升交点地理经度（从 GMST 计算） |
| 图表 | Chart.js，每条轨道要素可选独曲线，epoch 共 x 轴 |

## 开发

### 运行测试

```bash
npm install
npx playwright test
```

测试覆盖：TLE 解析（单条/多条/边界）、SGP4 数值精度、坐标变换守恒性、开普勒物理一致性、UI 元素可见性、Chart 交互。

### 项目约束

- 纯静态网页：HTML + CSS + JavaScript/TypeScript
- 浏览器原生 ES modules（`type="module"`），零构建工具
- 数据持久化仅使用 `localStorage` / IndexedDB
- 对外请求仅限公开 TLE 数据源

详见 [AGENTS.md](AGENTS.md)。

## 依赖

| 库 | 用途 | 许可证 |
|---|---|---|
| [satellite.js](https://github.com/shashwatak/satellite-js) | SGP4/SDP4 轨道预报 | MIT |
| [Chart.js](https://www.chartjs.org/) | 趋势图表渲染 | MIT |

## 许可

MIT
