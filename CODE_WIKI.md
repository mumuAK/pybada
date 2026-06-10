# pyBADA 项目 Code Wiki

> **pyBADA** — EUROCONTROL 开发的 Python 版航空器性能建模、轨迹预测与优化工具包。  
> 基于 BADA（Base of Aircraft Data）数据模型，支持 BADA3 / BADA4 / BADAH（直升机）/ BADAE（电动航空器）四个家族。

---

## 1. 项目概览

| 项目 | 信息 |
| :--- | :--- |
| 项目名称 | pyBADA |
| 当前版本 | 0.1.12 |
| 开发机构 | EUROCONTROL (EIH) |
| 许可证 | EUPL-1.2 |
| Python 要求 | >= 3.11.5 |
| 代码风格 | ruff / black |

### 1.1 功能定位
- 航空器气动与性能数据解析（BADA3 ASCII / BADA4 XML / BADAH XML）
- 标准大气（ISA）模型与速度单位转换（Mach / CAS / TAS / GS）
- 爬升、巡航、下降各阶段推力、阻力、燃油流量计算
- 轨迹点积分与航段级轨迹预测（支持定油门 / 定速 / 定爬升率等多种模式）
- 测地线计算（大圆、Vincenty 椭球、恒向线 RhumbLine、转弯模型）
- 磁偏角网格化查询
- 轨迹 CSV / Excel / KML 导出

---

## 2. 目录结构

```
workspace/
├── README.md
├── pyproject.toml              # 构建与依赖配置（hatchling）
├── src/
│   ├── aircraft/               # BADA 数据文件目录（随包发布）
│   │   ├── BADA3/DUMMY/        # BADA3 示例机型数据（.APF/.OPF/.PTF/.GPF 或 XML）
│   │   ├── BADA4/DUMMY/        # BADA4 示例机型数据（XML + 可选 PTF/PTD）
│   │   └── BADAH/DUMMY/        # 直升机示例数据
│   ├── data/
│   │   └── magneticDeclinationGridData.json   # 磁偏角网格数据
│   └── pyBADA/                 # 主源码包
│       ├── __init__.py
│       ├── aircraft.py         # 通用航空器/直升机抽象类（Bada, Airplane, Helicopter）
│       ├── atmosphere.py       # ISA 大气模型、速度模型、跨高度转换
│       ├── bada3.py            # BADA3 解析与性能计算（Parser, Bada3Aircraft）
│       ├── bada4.py            # BADA4 解析与性能计算（Parser, Bada4Aircraft）
│       ├── badaAircraft.py     # BadaAircraft 工厂/分派器（根据家族选择具体机型类）
│       ├── badaH.py            # BADAH 直升机解析与性能计算（Parser, BadaHAircraft）
│       ├── configuration.py    # 目录/资源路径、版本列表、机型列表查询
│       ├── constants.py        # 物理/几何/大气常量
│       ├── conversions.py      # 单位转换（长度/速度/时间/日期-POSIX）
│       ├── geodesic.py         # Haversine / Vincenty / RhumbLine / Turn 测地线家族
│       ├── magnetic.py         # Grid：磁偏角网格查询
│       ├── TCL.py              # 推力控制律 / 节流相关
│       ├── trajectoryPrediction.py  # 初始质量估计、巡航燃油消耗、Breguet-Leduc
│       ├── trajectorySegments.py    # 轨迹航段积分（定速平飞 / 定速爬升 / 定油门 等）
│       ├── flightTrajectory.py # 轨迹容器（DataFrame 化 + CSV/XLSX/KML 导出）
│       └── utils.py            # 标量/数组/xarray/pandas 向量化工具（_extract/_broadcast/_wrap）
├── examples/                   # 使用示例脚本
│   ├── BADAClimb.py
│   ├── BADAData.py
│   ├── BADAdescent.py
│   ├── combinedSlopeAndDestination.py
│   ├── geodesicCalculations.py
│   ├── optimumSpeedAndAltitude.py
│   ├── trajectoryAC.py
│   ├── trajectoryAC_GPS.py
│   ├── trajectoryHELI.py
│   └── ...
├── tests/                      # 单元测试
│   ├── atmosphereTest.py
│   └── load_test.py
└── docs/                       # Sphinx 文档源
```

---

## 3. 主要模块与职责

### 3.1 `aircraft.py` — 通用航空器抽象
> 文件：[aircraft.py](file:///workspace/src/pyBADA/aircraft.py)

| 类 | 职责 |
| :--- | :--- |
| `Bada` | 通用 BADA 家族工具：获取参数、转弯率/转弯半径/载荷因子/地速等与机型无关的几何/运动学计算 |
| `BadaFamily` | 纯标记/容器类，记录 `{BADA3, BADA4, BADAH, BADAE}` 布尔开关，用于分派 |
| `Airplane` | 固定翼通用模型，实现 `esf()`（能量分配因子），对应 const M / const CAS / 加速减速等多种模式 |
| `Helicopter` | 直升机通用模型，实现独立的 `esf()`，速度限制与空气密度相关 |

关键静态方法：

- `Bada.getBADAParameters(df, acName, parameters)` — 从 DataFrame 中提取某机型指定列
- `Bada.bankAngle(rateOfTurn, v)` / `Bada.rateOfTurn(v, nz)` — 转弯率↔坡度互算
- `Bada.turnRadius(v, nz)` / `Bada.turnRadius_bankAngle(v, ba)` — 转弯半径
- `Bada.GS(tas, gamma, Ws)` — 考虑航迹角与顺风的地速
- `Airplane.esf(**kwargs)` — 爬升/下降性能中的能量分配因子（动能 vs 势能分配）
- `Helicopter.esf(**kwargs)` — 直升机版本 ESF

### 3.2 `atmosphere.py` — ISA 标准大气模型
> 文件：[atmosphere.py](file:///workspace/src/pyBADA/atmosphere.py)

对外暴露的核心函数（全部支持 `float/np.ndarray/pandas.Series/pandas.DataFrame/xarray.DataArray`）：

| 函数 | 说明 |
| :--- | :--- |
| `theta(h, deltaTemp)` | 无量纲温度 `T/T0`，支持对流层（h<11km）与平流层分段 |
| `delta(h, deltaTemp)` | 无量纲压力 `p/p0`，含平流层指数衰减 |
| `sigma(h, deltaTemp, theta=None, delta=None)` | 无量纲密度 `ρ/ρ0`；可直接传入 theta/delta 避免重复计算 |
| `aSound(theta)` | 当地声速 `[m/s]` |
| `mach2Tas(Mach, theta)` / `tas2Mach(v, theta)` | 马赫数与真空速互转 |
| `tas2Cas/Cas2Tas(tas, delta, sigma)` | 真空速↔校准空速（带压缩性修正） |
| `mach2Cas/Cas2Mach(Mach, theta, delta, sigma)` | 马赫数↔校准空速 |
| `crossOver(cas, Mach)` | CAS 与 Mach 等值的“交叉高度”计算 |
| `pressureAltitude(pressure, QNH=101325)` | 由气压反算气压高度 |
| `ISATemperatureDeviation(temperature, pressureAltitude)` | ISA 温度偏差 |
| `atmosphereProperties(h, deltaTemp)` | 一次性返回 `[theta, delta, sigma]` |
| `convertSpeed(v, speedType, theta, delta, sigma)` | 通用入口，输入 "CAS"/"TAS"/"M"，返回 `[M, CAS, TAS]` |

实现模式：所有对外函数都通过 `utils._extract → 核心计算 → utils._wrap` 的形式进行“类型无关”处理，既支持标量也支持多维数组。

### 3.3 `conversions.py` — 单位与日期转换
> 文件：[conversions.py](file:///workspace/src/pyBADA/conversions.py)

- 线性换算族：`ft2m / nm2m / kt2ms / lb2kg / deg2rad / rad2deg / m2ft / m2nm / ms2kt / kg2lb / s2h / hp2W`
- 日期/POSIX：`date2posix / unix2date`
- 统一通过 `_unit_converter(factor)` 动态生成：同一套实现自动覆盖标量/NumPy/Pandas/xarray

### 3.4 `constants.py` — 常量集合
> 文件：[constants.py](file:///workspace/src/pyBADA/constants.py)

| 常量 | 含义 | 数值/单位 |
| :--- | :--- | :--- |
| `g` | 重力加速度 | 9.80665 m/s² |
| `R` | 空气气体常数 | 287.05287 J/(kg·K) |
| `temp_0, p_0, rho_0` | 海平面 ISA 温/压/密度 | 288.15 K, 101325 Pa, 1.225 kg/m³ |
| `temp_h` | 对流层温度递减率绝对值 | 0.0065 K/m |
| `temp_11, p_11, h_11` | 对流层顶参数 | 216.65 K, 22632.04 Pa, 11000 m |
| `Agamma, Amu` | 绝热指数 γ=1.4，μ=(γ-1)/γ |
| `AVG_EARTH_RADIUS_KM` | 地球平均半径 | 6371 km |
| `a, b, f` | WGS-84 椭球长/短半轴与扁率 |

### 3.5 `configuration.py` — 路径/目录/列表工具
> 文件：[configuration.py](file:///workspace/src/pyBADA/configuration.py)

- `getAircraftPath()` / `getDataPath()` — 通过 `importlib.resources` 定位包内资源目录
- `getVersionsList(badaFamily)` — 列出某家族下所有子版本
- `getAircraftList(badaFamily, badaVersion)` — 列出某版本下可用机型（自动识别 ASCII / XML 存储）
- `getAircraftListAndCategory(badaFamily, badaVersion)` — 同 `getAircraftList`，额外读取 BADA4 的 `release.csv` 以获得类别信息
- `safe_get(df, column, default)` — DataFrame 安全取值，防止 NaN/缺失列
- `list_subfolders(folderPath)` — 列子目录

### 3.6 `bada3.py / bada4.py / badaH.py` — 家族专用模块
| 模块 | 类 | 说明 |
| :--- | :--- | :--- |
| [bada3.py](file:///workspace/src/pyBADA/bada3.py) | `Parser`, `Bada3Aircraft` | 读取 BADA3 ASCII/XML 文件；提供 `CL/CD/D/Thrust/ff(...)` 等升阻/推力/燃油计算；含飞行包线 `flightEnvelope` |
| [bada4.py](file:///workspace/src/pyBADA/bada4.py) | `Parser`, `Bada4Aircraft` | 读取 BADA4 XML；提供更细粒度的 HLid/LG/构型切换；优化 `ff` 与马赫/高度相关模型 |
| [badaH.py](file:///workspace/src/pyBADA/badaH.py) | `Parser`, `BadaHAircraft` | 读取 BADAH XML；提供 `Preq/Pav/CP` 功率模型；直升机旋翼参数（半径、转速）加载 |

三者均实现类似 API：`Parser.parseXML(filePath, acName)` 返回 DataFrame；机型类（`Bada3Aircraft` / `Bada4Aircraft` / `BadaHAircraft`）从 DataFrame 构造，暴露 `CL / CD / D / Thrust / ff / Preq / Peng / Pav` 等核心方法。

### 3.7 `badaAircraft.py` — 家族分派工厂
> 文件：[badaAircraft.py](file:///workspace/src/pyBADA/badaAircraft.py)

- `BadaAircraft(badaFamily, badaVersion, acName, **kwargs)`：根据 `badaFamily`（"BADA3"/"BADA4"/"BADAH"）自动实例化对应家族的 `BadaXAircraft` 类。  
- 实现方式：`__new__` 分派 + `_FAMILY_MAP` 字典查找；未知家族会抛出 `ValueError`。

### 3.8 `trajectoryPrediction.py` — 宏观轨迹预测
> 文件：[trajectoryPrediction.py](file:///workspace/src/pyBADA/trajectoryPrediction.py)

| 函数 | 作用 |
| :--- | :--- |
| `cruiseFuelConsumption(AC, altitude, M, deltaTemp)` | 在给定高度、马赫数下计算巡航燃油流量（kg/s）；根据家族选择 BADA3/BADA4/BADAH 对应公式 |
| `breguetLeducInitialMass(AC, distance, GS, cruiseFuelFlow, payload, fuelReserve)` | 用 Breguet-Leduc 指数形式估算起飞初始质量 |
| `getInitialMass(AC, distance, altitude, M, payload=60, fuelReserve=3600, ...)` | 顶层入口：组合巡航耗油与 Breguet-Leduc，再通过 `min(max(m, OEW), MTOW)` 夹到包线内 |

### 3.9 `trajectorySegments.py` — 航段级轨迹积分
> 文件：[trajectorySegments.py](file:///workspace/src/pyBADA/trajectorySegments.py)

核心实现函数（全部返回 `pd.DataFrame`，列为 `Hp/TAS/CAS/GS/M/acc/ROCD/ESF/FUEL/FUELCONSUMED/Preq/Peng/Pav/THR/DRAG/time/dist/slope/mass/config/LAT/LON/HDGTrue/HDGMagnetic/BankAngle/ROT/comment` 等）：

| 函数 | 场景 |
| :--- | :--- |
| `constantSpeedLevel(AC, lengthType, length, speedType, v, Hp_init, m_init, deltaTemp, ...)` | 定速定高飞行（平飞/巡航段）；可选定航向或大圆；支持 `stepClimb` 自动阶跃爬升 |
| `constantSpeedROCD(AC, speedType, v, Hp_init, Hp_final, ROCDtarget, m_init, deltaTemp, ...)` | 定速定爬升率（或下降率）航段 |
| `constantThrustClimb(...)` | 定推力爬升（BADA3/BADA4 典型推力表查询模式） |
| `reducedPowerClimb(...)` | 减推力爬升，用于减噪/减磨 |
| `descendSegment(...)` | 下降段（速度/推力/减速板配置多种组合） |
| `turnSegment(...)` | 转弯段（结合 `geodesic.Turn` 与飞机性能） |

内部实现模式：

1. 计算步长（距离或时间）→ 2. 调用 `atmosphere` 得到 `θ/δ/σ` → 3. 查询机型 `CL/CD/D/Thrust/ff` → 4. 质量/燃油迭代更新 → 5. 若给定 LAT/LON/HDG，则用 `Vincenty/RhumbLine/Turn` 计算终点；6. 以 `flightTrajectory.FlightTrajectory.createFlightTrajectoryDataframe` 汇总为 DataFrame。

### 3.10 `flightTrajectory.py` — 轨迹容器与导出
> 文件：[flightTrajectory.py](file:///workspace/src/pyBADA/flightTrajectory.py)

| 类 | 说明 |
| :--- | :--- |
| `FlightTrajectory` | 容器类，内部以 `dict[Aircraft]->DataFrame` 形式保存多条轨迹 |

关键 API：

- `createFT()` — 生成空 DataFrame（固定列结构）
- `createFlightTrajectoryDataframe(dict)` — 将字典转为 DataFrame，自动处理不等长列表
- `addFT(AC, ft)` / `getFT(AC)` — 增/查
- `append(AC, ft, overwriteLastRow=False)` — 合并两段轨迹；自动修正 `time/dist/FUELCONSUMED` 累计量
- `cut(AC, parameter, threshold, direction="BELOW"/"ABOVE")` — 按参数阈值截断轨迹
- `removeLines(AC, n)` — 删除末尾 n 行
- `overwriteLastValue(AC, parameter, value)` — 修正单点
- `save2csv(path, sep)` / `save2xlsx(path)` / `save2kml(path)` — 三种导出格式；KML 使用 `simplekml`，输出 `LineString` + 高度挤出 + 黄色填充

### 3.11 `geodesic.py` — 测地线/导航几何
> 文件：[geodesic.py](file:///workspace/src/pyBADA/geodesic.py)

| 类 | 模型 | 典型方法 |
| :--- | :--- | :--- |
| `GeodesicCommon` | 公共工具 | `requiredSlope(waypoint_init, waypoint_final)` 计算两点所需斜率；`destinationPointApplyingSlopeForDistance` 带爬升率的目的地计算 |
| `Haversine` | 球形地球大圆 | `distance`, `destinationPoint`, `bearing`（粗精度，快） |
| `Vincenty` | WGS-84 椭球 | `distance_bearing`, `distance`, `bearing_initial/final`, `destinationPoint_finalBearing`（高精度，迭代） |
| `RhumbLine` | 等角航线（loxodrome） | `distance`, `bearing`, `destinationPoint`, `loxodromic_mid_point`, `loxodromic_power_interpolation`（2ⁿ-1 点均匀插值） |
| `Turn` | 转弯几何 | `destinationPoint_finalBearing(...)` 根据速率/方向/时间更新位置与航向；`distance(...)` 计算转弯弧长 |

> 设计选择：轨迹计算默认使用 `Vincenty`（高精度），等角/恒定航向段使用 `RhumbLine`，转弯使用 `Turn`。

### 3.12 `magnetic.py` — 磁偏角网格
> 文件：[magnetic.py](file:///workspace/src/pyBADA/magnetic.py)

| 类/方法 | 说明 |
| :--- | :--- |
| `Grid(inputJSON=None)` | 从 JSON 网格数据读取 `{LAT, LON, declination}`，默认从包内 `data/magneticDeclinationGridData.json` 读取 |
| `Grid.getMagneticDeclination(LAT, LON)` | 通过最近网格点（`bisect` 二分查找）返回磁偏角（度）；越界返回 `None` |

用于：将真航向 `HDGTrue` 换算成磁航向 `HDGMagnetic = HDGTrue - declination`。

### 3.13 `TCL.py` — 推力控制律
> 文件：[TCL.py](file:///workspace/src/pyBADA/TCL.py)

提供 “节流/推力级别 → 实际推力” 映射的通用逻辑（不同家族具体实现不同）。典型用法：将 `MCT/MCTB/MTO/MCNT` 等评级转成数值推力（kg/s 或 N），再交由 `trajectorySegments` 使用。

### 3.14 `utils.py` — 通用向量工具
> 文件：[utils.py](file:///workspace/src/pyBADA/utils.py)

核心工具函数：

- `proper_round(x, dec)` — 半入舍入（`ROUND_HALF_UP`）矢量化，覆盖 `float/np/pd/xr`
- `_extract(x)` — 任何类型 → `np.ndarray` 或 `float`
- `_broadcast(*arrays)` — 自动广播；对 `(1D, ND)` 做维度对齐
- `_wrap(core, original)` — 将数组还原回输入类型（DataArray / Series / DataFrame / float）
- `_vectorized_wrapper(func, *args)` — 通用“类型保护”包装器，用于 `atmosphere.convertSpeed` 等

使得 `atmosphere`、`conversions` 等模块无需重复处理类型分派。

---

## 4. 依赖关系图

```
                                 外部依赖
                   ┌──────────── numpy, scipy, pandas,
                   │            simplekml, xarray, XlsxWriter
                   ▼
             ┌──────────────┐
             │  constants   │
             └──────┬───────┘
                    │
             ┌──────▼───────┐    ┌──────────────┐
             │ conversions  │◀───│    utils     │
             └──────┬───────┘    └──────▲───────┘
                    │                    │
             ┌──────▼───────┐            │
             │  atmosphere  │────────────┘
             └──────┬───────┘
                    │
   ┌────────────────┼────────────────┬──────────────────┐
   │                │                │                  │
┌──▼──┐         ┌───▼───┐       ┌────▼─────┐      ┌─────▼────┐
│bada3│         │ bada4 │       │ badaH     │      │ aircraft │
└──┬───┘         └───┬───┘       └────┬─────┘      └─────┬────┘
   │                │                │                  │
   └────────┬───────┼────────────────┘                  │
            │       │                                  │
       ┌────▼───────▼──┐                            ┌──▼──┐
       │ badaAircraft  │                            │ TCL │
       └──────┬────────┘                            └──┬───┘
              │                                        │
       ┌──────▼────────┐                               │
       │ trajectory...  │◄──────────────────────────────┘
       │ (Prediction)   │
       └──────┬─────────┘
              │
       ┌──────▼─────────┐      ┌────────────┐
       │ flightTrajectory│─────▶│ geodesic   │
       └─────────────────┘      └──────┬─────┘
                                       │
                                ┌──────▼─────┐
                                │ magnetic   │
                                └────────────┘
```

### 4.1 关键调用关系（高层）

1. 机型加载：`configuration.getAircraftPath → badaAircraft.BadaAircraft("BADA4", ...) → Parser.parseXML → 构造 Bada4Aircraft`
2. 性能点计算：`BadaXAircraft.CL/CD/D/Thrust/ff(...)` 内部会多次调用 `atmosphere.theta/delta/sigma/mach2Tas/...`
3. 轨迹生成：`trajectorySegments.constantSpeedLevel(...)` 调用 `atmosphere` 得到大气参数，再调用 `BadaXAircraft` 的性能方法，最后把点列表交给 `FlightTrajectory.createFlightTrajectoryDataframe`
4. 轨迹后处理：`FlightTrajectory.append/cut/save2kml`；KML 导出依赖 `simplekml`
5. 导航定位：`Vincenty.destinationPoint_finalBearing` + `Turn.destinationPoint_finalBearing` 结合 `magnetic.Grid.getMagneticDeclination` 给出真/磁航向

---

## 5. 数据流与核心计算链路

以“计算固定翼飞机从 A 机场爬升到巡航高度、巡航、下降到 B 机场”为例，完整数据流为：

1. **加载机型**：`ac = BadaAircraft(badaFamily="BADA3", badaVersion="3.12", acName="A320-214")`
2. **读取初始条件**：`Hp_init, M_ref, payload, fuel_reserve, deltaTemp`
3. **估算起飞质量**：`m0 = getInitialMass(ac, distance, alt_cruise, M, payload, fuel_reserve, deltaTemp)`
   - 内部：`atmosphere.atmosphereProperties → cruiseFuelConsumption → breguetLeducInitialMass`
4. **爬升段**：`constantSpeedROCD(ac, "CAS", v_cas, Hp_init, Hp_cruise, ROCDtarget, m0, deltaTemp)`
   - 每步：`θ/δ/σ → 速度转换 → CL/CD → Drag → Thrust → ff → Δmass → LAT/LON/HDG`
5. **巡航段**：`constantSpeedLevel(ac, "DISTANCE", dist_cruise, "M", M_cruise, Hp_cruise, m1, deltaTemp)`
   - 可选 `stepClimb=True`：每步比较 `(TAS_up/FF_up)` 是否更优，若 `ROCD_up ≥ ROCD_min` 则阶跃爬升
6. **下降段**：`descendSegment(ac, ...)`（本质是带负 ROCD 的定速/定油门段）
7. **合并与导出**：
   ```python
   ft = FlightTrajectory()
   ft.addFT(ac, climb_df)
   ft.append(ac, cruise_df)
   ft.append(ac, descend_df)
   ft.save2kml("./output")
   ft.save2csv("./output")
   ```

---

## 6. 扩展点与二次开发建议

| 扩展方向 | 建议入口 |
| :--- | :--- |
| 新增 BADA 家族（如 BADAE 2.0） | 在 `badaAircraft.py` 的 `_FAMILY_MAP` 增加键，新建 `badaE.py` 实现 `BadaEAircraft` 与 `Parser`，参考 `badaH.py` |
| 新型燃油模型 / 电动模型 | 在对应家族的 `ff / Preq / Pav / SOCrate` 方法重载；电动模型已有 `BadaEAircraft` 模板 |
| 新的轨迹模式（如垂直 profile 最优控制） | 新增 `trajectorySegments.optimalClimb(...)`，复用现有 `atmosphere/性能 API`，返回统一 DataFrame |
| 增加导出格式（如 GeoJSON / GPX） | 在 `FlightTrajectory` 中新增 `save2geojson(...)`，数据来源已是经纬度 + 高度 |
| 不同大气模型（非 ISA） | 重写 `atmosphere` 中的核心 `_theta_core/_delta_core`，其他函数无需改动 |
| 新增性能指标（如 NOx、噪声） | 在家族类中增加 `NOx(...)` 等方法；在 `FlightTrajectory` 中新增列并在 `trajectorySegments` 中写入 |

---

## 7. 运行与开发方式

### 7.1 安装

```bash
# 从 PyPI
pip install pyBADA

# 从源码（开发模式）
git clone https://github.com/eurocontrol-bada/pybada
cd pybada
pip install .
pip install .[dev]        # 含 sphinx/ruff/pytest/matplotlib/folium 等
```

### 7.2 运行测试

```bash
python3 -m pytest tests/
```

### 7.3 代码质量

```bash
ruff check src/            # 静态检查
ruff format src/           # 格式化
```

### 7.4 运行示例

```bash
python3 examples/trajectoryAC.py
python3 examples/optimumSpeedAndAltitude.py
python3 examples/geodesicCalculations.py
```

### 7.5 构建文档

```bash
cd docs
make html
# 输出于 docs/_build/html/
```

---

## 8. 关键文件与行数（快速导航）

| 文件 | 定位 |
| :--- | :--- |
| [aircraft.py](file:///workspace/src/pyBADA/aircraft.py) | 通用飞机/直升机抽象与转弯运动学 |
| [atmosphere.py](file:///workspace/src/pyBADA/atmosphere.py) | ISA 大气模型与速度转换 |
| [bada3.py](file:///workspace/src/pyBADA/bada3.py) | BADA3 解析与性能 |
| [bada4.py](file:///workspace/src/pyBADA/bada4.py) | BADA4 解析与性能 |
| [badaH.py](file:///workspace/src/pyBADA/badaH.py) | BADAH 解析与性能 |
| [badaAircraft.py](file:///workspace/src/pyBADA/badaAircraft.py) | 工厂分派 |
| [configuration.py](file:///workspace/src/pyBADA/configuration.py) | 路径与列表工具 |
| [constants.py](file:///workspace/src/pyBADA/constants.py) | 物理常量 |
| [conversions.py](file:///workspace/src/pyBADA/conversions.py) | 单位转换 |
| [geodesic.py](file:///workspace/src/pyBADA/geodesic.py) | 大圆/椭球/等角/转弯 |
| [magnetic.py](file:///workspace/src/pyBADA/magnetic.py) | 磁偏角网格 |
| [TCL.py](file:///workspace/src/pyBADA/TCL.py) | 推力控制律 |
| [trajectoryPrediction.py](file:///workspace/src/pyBADA/trajectoryPrediction.py) | 巡航油耗与初始质量 |
| [trajectorySegments.py](file:///workspace/src/pyBADA/trajectorySegments.py) | 航段积分 |
| [flightTrajectory.py](file:///workspace/src/pyBADA/flightTrajectory.py) | 轨迹容器与导出 |
| [utils.py](file:///workspace/src/pyBADA/utils.py) | 向量化工具 |

---

## 9. 常见问题

- **Q：如何知道某机型支持哪个家族？**  
  A：使用 `configuration.getAircraftList(family, version)` 或 `getVersionsList(family)` 查看已安装版本；具体飞机家族信息由 BADA 数据文件目录结构决定。
- **Q：能否用非 ISA 条件进行计算？**  
  A：可以，所有大气函数接受 `deltaTemp`（相对于 ISA 的温度偏差，单位 K）。对非标准大气剖面，可以在航段间分块调用并传入不同 `deltaTemp`。
- **Q：轨迹 DataFrame 的列太多，需要简化导出？**  
  A：在 `save2csv`/`save2xlsx` 之前自行切片 `df[[needed cols]]`，或使用 `FlightTrajectory.getAllValues/getFinalValue` 选取特定参数。
- **Q：如何扩展到实时天气？**  
  A：将外部风场/温度场预处理为每个航段的 `deltaTemp`、`Ws`（纵风分量）、`heading` 修正，再调用 `trajectorySegments` 的各函数即可。

---

*本 Code Wiki 基于源码静态分析生成，若版本升级请以最新 `docs/source/` 官方文档为准。*
