# qe_msd.py — QE MD 轨迹的 MSD / 扩散系数分析

脚本位置：`/home/zpc/ai/qe_msd.py`
配套工具：`qe_md_traj.py`（只做 `.mdtrj → xyz/axsf` 转换，不算 MSD）

读取 Quantum ESPRESSO 的 MD 轨迹（`.mdtrj` / `.axsf` / `.xyz`），按元素或按编号选原子，
计算带**多时间原点平均**的均方位移，输出 x/y/z 分量与总量，并可选做线性拟合给出扩散系数。

```
MSD(τ) = 1/(N_atoms · N_origins) · Σ_t Σ_a |r_a(t+τ) − r_a(t)|²
```

---

## 1. 快速开始

```bash
# 全部原子
/home/zpc/miniconda3/bin/python3 ~/ai/qe_msd.py mycalc.mdtrj

# 只算 Li 亚晶格，跳过前 1 ps 平衡，拟合 1–4 ps
/home/zpc/miniconda3/bin/python3 ~/ai/qe_msd.py mycalc.mdtrj \
    --species Li --start-frame 1000 --fit 1:4 -o li_msd.dat

# 指定编号的原子（1 基）
/home/zpc/miniconda3/bin/python3 ~/ai/qe_msd.py mycalc.mdtrj --atoms 1,9-16

# 只有 axsf：给每帧时间 + 最小镜像展开
/home/zpc/miniconda3/bin/python3 ~/ai/qe_msd.py run.axsf \
    --species Li --dt 0.9676 --unwrap -o li_msd.dat

# 查原子编号 / 元素对照表
/home/zpc/miniconda3/bin/python3 ~/ai/qe_msd.py mycalc.mdtrj --list-atoms

# 与 QE 自带 <prefix>.msd.dat 同定义（单原点 t=0、全原子、全滞后）
/home/zpc/miniconda3/bin/python3 ~/ai/qe_msd.py mycalc.mdtrj \
    --origin-stride 1000000000 --max-lag-frac 1.0
```

解释器说明：`numpy` 只在 `/home/zpc/miniconda3/bin/python3`（base）和 `gpaw` 环境里有，
`cal` 环境没有。脚本在无 numpy 时自动改用纯 Python 内核（结果逐位相同，只是慢些，
会自动减少时间原点数）。需要 `--plot` 时也要用有 matplotlib 的解释器。

---

## 2. 参数含义

### 2.1 输入与格式

| 参数 | 默认 | 含义 |
|---|---|---|
| `traj`（位置参数） | 必给 | 轨迹文件：`.mdtrj` / `.axsf` / `.xyz` |
| `-f, --format` | `auto` | 强制指定格式；默认按扩展名判断，扩展名不认识时报错 |
| `-o, --out` | `<stem>_msd.dat` | MSD 表输出路径；`-o -` 直接打印到屏幕 |

### 2.2 原子选择（`--species` 与 `--atoms` 互斥，同时给会报错）

| 参数 | 含义 |
|---|---|
| `--species Li` / `Li,Zr` | 选该类元素的**全部**原子；需要元素标签（自动找 `<prefix>.save/data-file-schema.xml`、同目录 `md.in`/`pw.in`，或下面两个参数） |
| `--atoms 1,5,17-20` | 按 **1 基编号**选具体原子，逗号+区间，去重保序 |
| `--structure md.in` | 指定从哪个 QE 输入读元素标签和晶胞 |
| `--elems "Cl:48 Li:16 Zr:8"` | 手写分块标签（没有 input / XML 时用） |
| `--nat 72` | 强制原子数（正常不用给，原子数会自动推断） |
| `--cell` / `--no-cell` | 强制声明 mdtrj 每帧是否含 9 个晶胞分量；默认自动判断（QE `md` 永远含，通常不用给） |
| `--list-atoms` | 打印 `编号 → 元素 → 首帧坐标` 表后退出 |

### 2.3 帧与时间

| 参数 | 默认 | 含义 |
|---|---|---|
| `--start-frame N` | 1 | 起始帧（1 基），用于丢掉平衡阶段 |
| `--end-frame N` | 全部 | 结束帧，`0` = 到最后一帧 |
| `--stride N` | 1 | 每 N 帧取一帧；等价于拉长采样间隔。`--unwrap` 时慎用 |
| `--time-unit {ps,fs,au}` | `ps` | **仅 mdtrj**：第一列时间的单位（QE 实际写 ps；`au` = ℏ/Ry = 0.0483777 fs） |
| `--dt FS` | 无 | **仅 axsf/xyz**：每帧多少 fs。不给就先读同目录 QE 输入的 `dt`（a.u. → fs），再不行按 1 fs/帧并警告 |
| `--keep-duplicates` | 关 | 保留时间戳重复的帧。QE 会把初始帧写两遍，默认丢掉后一帧，使时间轴严格单调 |
| `--unwrap` | 关 | 最小镜像展开坐标（用每帧晶胞），仅对折回盒子的 axsf/xyz 需要；mdtrj 会提示忽略 |

### 2.4 MSD 计算

| 参数 | 默认 | 含义 |
|---|---|---|
| `--max-lag-frac F` | `0.25` | 最大滞后 = 轨迹长度的这个比例。取 1/4 是惯例：滞后越长可用原点越少、尾部越噪 |
| `--max-lag-ps T` | 无 | 直接用 ps 指定最大滞后，**覆盖** `--max-lag-frac` |
| `--origin-stride N` | 0（自动） | 每隔 N 帧取一个时间原点。0 = 自动：有 numpy 取 1（全部原点），无 numpy 按工作量预算自动放大；给极大值（如 `1000000000`）即退化为**单原点 t=0**，等同 QE `.msd.dat` 的定义 |

### 2.5 输出、拟合与图

| 参数 | 默认 | 含义 |
|---|---|---|
| `--fit A:B` | 滞后区间的**上半段** | 线性拟合窗口（ps），`MSD = slope·t + intercept` |
| `--no-fit` | 关 | 只出表、不拟合 |
| `--per-atom FILE` | 无 | 在**最大滞后**处写每个原子的 `msd_x/msd_y/msd_z/tot`，看哪几个 Li 在动 |
| `--plot PNG` | 无 | 出图：左线性、右 log-log（斜率≈1 表示进入扩散区），需 matplotlib |
| `-q, --quiet` | 关 | 不打印摘要（表文件、per-atom、plot 照常生成） |

---

## 3. 输出表各列

```
time_ps  time_fs  msd_x  msd_y  msd_z  msd_tot  n_origins
```

- `time_ps` / `time_fs`：**滞后时间 τ**（不是某帧的绝对时刻），从 0 到 τ_max；
- `msd_x/y/z/tot`：单位 Å²，`msd_tot = msd_x + msd_y + msd_z`；
- `n_origins`：该 τ 实际参与平均的原点数 = 总帧数 − τ/dt，用来判断尾部是否可靠。

表头以 `#` 开头，可直接 `numpy.loadtxt`。

---

## 4. 扩散系数（D）约定

对选定窗口做**一次**最小二乘拟合 `MSD = slope·t + intercept`（不是局部斜率），然后：

| 量 | 公式 |
|---|---|
| 三维 | `D_3D = slope_tot / 6` |
| 单方向 | `D_x = slope_x / 2`（y、z 同理），且 `D_x + D_y + D_z ≈ D_3D` |
| 单位 | `1 Å²/ps = 1×10⁻⁴ cm²/s = 1×10⁻⁸ m²/s` |

**D 依赖拟合窗口**，报告结果时应注明窗口。默认窗口 = 滞后区间上半段，
可用 `--fit A:B` 覆盖。

---

## 5. 为什么 MSD 只到 1.2 ps（常见疑问）

以 `~/QE/LZC/1000md` 为例（5000 步 × dt=20 a.u. = 0.9676 fs）：

```
frames    : 5000 selected ...                              ← 轨迹 5000 帧
time      : 0.9676 .. 4837.7687 fs (0.0010 .. 4.8378 ps)   ← 轨迹总长 4.84 ps
lag range : 1250 frames, 0 .. 1.2094 ps                    ← MSD 只算到 τ = 1.21 ps
```

MSD 表的横轴是**滞后 τ**，不是绝对时间。τ_max 由 `--max-lag-frac`（默认 0.25）决定：
`0.25 × 4999 帧 ≈ 1250 帧 = 1.21 ps`。

原因：τ 处的原点数 = 总帧数 − τ/dt，τ 越大原点越少：

| τ | 可用时间原点数 |
|---|---|
| 1.2 ps | ≈ 3750 |
| 2.4 ps | ≈ 2500 |
| 4.8 ps | **1**（只有第 0 帧 vs 最后一帧） |

尾巴上只剩一两个原点时，MSD 由个别 Li 跳跃事件主导，拟合无意义，所以惯例只取 1/4～1/3。

想看全长：`--max-lag-frac 1.0`（或 `--max-lag-ps 4.8`）。实测对比（Li，1000 K，4.84 ps 轨迹）：

| | τ_max | 拟合窗口 | slope_tot (Å²/ps) | D_3D (cm²/s) | R² | 截距 (Å²) |
|---|---|---|---|---|---|---|
| 默认 | 1.21 ps | 0.60–1.21 | 2.510 | 4.18×10⁻⁵ | 0.9985 | 0.68 |
| 全长 | 4.84 ps | 0.60–4.80 | 1.959 | 3.27×10⁻⁵ | 0.9596 | 1.47 |

两者都对但含义不同：默认窗口落在扩散平台、原点充足；全长窗口末端只剩 1 个原点，
曲线开始弯（截距也变大），斜率被拉低。建议：用全长看曲线形状，用 `--fit` 选平台区算 D。

---

## 6. 周期性边界条件（PBC）

MSD 在长滞后下只有在**连续坐标**上才有意义，脚本按格式分别处理：

| 格式 | 处理 |
|---|---|
| `.mdtrj` | QE 输出的就是展开坐标，无需处理（若加 `--unwrap` 会提示并忽略） |
| `.axsf` / `.xyz` | 坐标通常折回晶胞。脚本会抽查相邻帧，若位移在分数坐标下超过半个晶胞就打印警告；加 `--unwrap` 则做最小镜像展开 |

`--unwrap` 的实现：把相邻帧位移转到分数坐标 `f = Δr·A⁻¹`，减去 `round(f)·A`；
用的是**每帧自己的晶胞**，因此 NPT / `vc-md` 变晶胞的动画也正确。

注意事项：
- `--unwrap` 要配 `--stride 1`。抽样后真实位移可能超过半个晶胞，会被错误折叠（脚本会提示）；
- 实测：把坐标人为折回晶胞后，`--unwrap` 结果与原始轨迹逐位相同（2.51106 Å²/ps）；
  不加则 slope 从 2.51 虚高到 5.31（D 高约 2.1 倍）；
- 脚本不做质心扣除（NVT+Nosé 下 4.8 ps 内质心漂移仅 0.27 Å，可忽略）。

---

## 7. 格式与验证

| | `.mdtrj` | `.axsf` |
|---|---|---|
| 时间轴 | 文件内自带（ps） | **没有**，必须 `--dt`，给错则 D 直接错 |
| 坐标 | QE 已展开 | 通常折回，需要 `--unwrap` |
| 元素/原子数 | 需查 `.save` 或 `md.in` | 自带 |
| 实测 Li slope | 2.510 Å²/ps | 2.511 Å²/ps |

`.mdtrj` 每帧一行：`time(ps) T_target E_total` + 9 个晶胞分量 + `nat×3` 坐标（Å）。
看起来"只有数字"是因为没有元素名/原子数这类元数据，脚本会自己从
`<prefix>.save/data-file-schema.xml` 或 `md.in` 取。优先用 `.mdtrj`。

验证结果：
- 与 QE 自带 `mycalc.msd.dat` 对比：`--origin-stride 1000000000 --max-lag-frac 1.0`
  （单原点、全原子）在 5000 帧上最大相对偏差 **7.9×10⁻⁶**；
- `.mdtrj` / `.axsf` / `.xyz` 三种输入的 Li 结果相差 < 0.1%；
- numpy 与纯 Python 内核输出逐位相同。
