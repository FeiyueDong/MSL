# MSL 基础统计与信号关系分析能力扩展开发计划

- 开发阶段：REST Quality C++ 建设前置阶段（MSL 独立开发）
- 目标仓库：`FeiyueDong/MSL`，`main` 分支
- 参考基线：`b569d9890a1d4510f451453bb8af38bba9850972`（MSL 1.0.0）
- 建议目标版本：1.1.0（完成验收后根据实际变更确认）
- 状态：待实施

## 1. 开发背景及目标

REST Python Quality 4.0 已完成 61 项 A/B 类方法的正式实现、默认分析方案、标准结果体系和 Q01–Q06 跨语言基准。后续 C++ Quality 将以此作为算法参考，在 REST `dev` 中重建既有 `rest_quality` 的核心实现。

本阶段先在 MSL 中完善具有通用数学意义的基础算法，减少未来 Quality 对统计和信号处理算法的重复实现，同时为其他科研计算提供可复用能力。MSL 不承担监测数据质量评价、楼层关系、对象选择、数据修复等 REST 专用职责。

本轮完成以下建设：

1. 新增轻量 Statistics 模块，覆盖描述性统计、分位数、稳健统计、Pearson 相关及简单拟合。
2. 新增 FFT 逐重叠归一化互相关，保留已有直接法。
3. 扩展周期窗及 Welch 的计算选项，支持逐段去均值和单边谱。
4. 新增多通道共享 Welch 计算及指定互谱对的结果组织。
5. 新增基于自谱、互谱的 MSC 相干计算，并进行必要的内部数值与性能优化。
6. 完成独立数值验证、原有接口兼容回归及文档更新。

本次“第一阶段”指上述完整 MSL 前置开发，内部包含 M1–M6 六个子任务，不包含 REST Quality 重建或 REST 子模块更新。

## 2. 开发基线与设计约定

### 2.1 参考资料

以实际本地检出源码为准，开始前核对 HEAD、工作区状态及以下参考内容。如与计划基线不同，应记录实际版本及差异，不擅自覆盖用户的其他改动。

| 来源 | 用途 |
| --- | --- |
| [MSL main 基线](https://github.com/FeiyueDong/MSL/tree/b569d9890a1d4510f451453bb8af38bba9850972) | 当前实现、构建及公共接口 |
| `docs/index.md`、`docs/developer-guide.md`、`docs/compatibility.md` | 项目设计、测试及兼容约定 |
| `include/msl/signal/cross_covariance.hpp` | 已有逐重叠直接相关 |
| `include/msl/signal/window.hpp`、`power_spectral_density.hpp`、`fft.hpp`、`detrend.hpp` | 窗、谱及FFT实现 |
| `include/msl/matrix/real_matrix_view.hpp`、`martrix_decompose.hpp` | 只读视图及分解接口 |
| [REST Python Quality 4.0 基线](https://github.com/FeiyueDong/rest_python/tree/ca8c8e24871d16c56b9d564366c2b7faefd943e6) | 数值需求及对照定义 |
| `src/rest_algorithm/quality/{statistics,temporal,spectral}.py`（Python仓库） | 统计、互相关、Welch具体实现 |
| `docs/quality/algorithms/`、`reference/quality/`（Python仓库） | 算法原理、正式定义及跨语言基准 |

Python 代码为开发和离线验证参考，不是 MSL 构建或运行依赖；MSL 不依赖 REST、Python、SciPy 或 MATLAB。

### 2.2 必须保持的设计原则

- 保持 C++20、header-only、Eigen3 唯一外部 C++ 依赖和现有 Xmake 产品入口。
- 沿用 `msl::<module>` 命名空间、snake_case 函数、现有结构体及枚举命名风格；按数学功能组织头文件，新增模块提供聚合头文件。
- 向量输入优先使用 `std::span<const double>`；数组结果尽量同时提供拥有型返回值和调用者缓冲区重载。输出缓冲区不代表内部零分配。
- 矩阵使用现有 `matrixd`、`matrixc`、`const_matrixd_view`，保持列主序，不引入张量或其他矩阵容器。
- 不要求建立有状态计算器、全局缓存或新的公共 FFT 计划管理系统。必要工作空间限定于单次计算。
- 公共函数校验形状、范围、参数；新接口对非有限输入默认拒绝，不自动删除样本，不承担掩码和缺段组织。
- 优先采用增量接口，**保留已有函数签名、默认参数、返回类型、include 路径及数学语义**。确需调整内部实现时，保留原有有效输入的计算口径，记录舍入差异和明确的错误修复。
- 不新增 REST 相关业务类型、配置、现象或异常阈值；不为本次需求改造其他无关模块。

本文件接口签名为设计目标，允许因重载解析、头文件依赖或现有类型适配进行必要的小范围调整；不得无记录地改变已确认的数学定义和兼容原则。

## 3. M1：Statistics 模块

### 3.1 文件及接口组织

```text
include/msl/statistics.hpp
include/msl/statistics/
    descriptive.hpp
    quantile.hpp
    correlation.hpp
    regression.hpp
```

命名空间 `msl::statistics`。不建立概率分布、假设检验或复杂统计推断体系。

### 3.2 描述性统计

建议公共接口：

```cpp
double mean(std::span<const double> x);
double variance(std::span<const double> x, std::size_t ddof = 0);
double stddev(std::span<const double> x, std::size_t ddof = 0);
double rms(std::span<const double> x);

struct descriptive_result {
    std::size_t count{};
    double minimum{}, maximum{}, mean{};
    double variance{}, stddev{}, rms{};
};

descriptive_result describe(std::span<const double> x,
                            std::size_t ddof = 0);
```

数学定义：`mean = Σx/N`；`variance = Σ(x-mean)^2/(N-ddof)`；`stddev = sqrt(variance)`（数学定义）；`rms = sqrt(Σx²/N)`。默认 `ddof=0` 与 Python Quality 一致。`describe()` 复用基础统计过程，不默认排序或计算分位数。

实现要求：

- 使用稳定的中心化、尺度缩放或等价稳定算法，避免直接由 `E[x²]-E[x]²` 计算方差。
- 方差可能溢出或下溢而标准差仍可表示，`stddev` 不得简单依赖已经溢出或下溢的 `double variance`；RMS 同理。
- 有限常值序列的离散度应精确为零；避免大偏置下仍可表示的小变化被人为抹去。
- 不以 `long double` 必然比 `double` 精度高为实现前提。
- 空序列、非有限输入、`ddof >= N` 抛出 `std::invalid_argument`。对于合法输入但结果本身不可表示的情况，保留 IEEE 非有限结果（如溢出为 Inf），不得静默置零；在文档中明确。

### 3.3 分位数及稳健统计

```cpp
double quantile(std::span<const double> x, double probability);
std::vector<double> quantile(std::span<const double> x,
                             std::span<const double> probabilities);
void quantile(std::span<const double> x,
              std::span<const double> probabilities,
              std::span<double> output);
double median(std::span<const double> x);
double mad(std::span<const double> x);
double iqr(std::span<const double> x);
```

采用线性分位数：令升序样本为 `v[0..N-1]`，`h=(N-1)p`，`j=floor(h)`，`g=h-j`，则 `Q(p)=(1-g)v[j]+g*v[min(j+1,N-1)]`。与 Python Quality 的线性分位数一致。

- `median = Q(0.5)`；`IQR = Q(0.75)-Q(0.25)`；`MAD = median(abs(x-median(x)))`，不乘 1.4826。
- 概率必须有限且位于 [0,1]。多分位数结果保留请求顺序，包括重复概率；输出长度严格匹配。
- 不修改输入。多分位数共用排序或选择过程，避免每个概率重复复制和排序。
- 注意正负极端数值的插值与 MAD 差值，不能因可避免的中间溢出产生错误结果。

### 3.4 Pearson 相关与简单拟合

```cpp
double pearson(std::span<const double> x,
               std::span<const double> y);

struct linear_fit_result {
    double slope{};
    double intercept{};
    double residual_rms{};
};
linear_fit_result fit_proportional(std::span<const double> x,
                                  std::span<const double> y);
linear_fit_result fit_affine(std::span<const double> x,
                            std::span<const double> y);
```

- Pearson 为中心化内积除以两侧中心化范数；长度一致且至少两个样本；零方差返回 NaN，与现有 `xcorr_normalized` 一致。
- 比例拟合 `y=a*x`，`a=Σxy/Σx²`、`b=0`；仿射拟合 `y=a*x+b`，`a=Σ[(x-mean_x)(y-mean_y)]/Σ[(x-mean_x)²]`，`b=mean_y-a*mean_x`；残差 RMS 按实际 `N` 归一化。
- 比例拟合至少一个样本，仿射拟合至少两个样本；参考量零能量或零方差导致参数不可唯一确定时，建议沿用 Polynomial 模块秩亏拟合的 `std::runtime_error` 约定，不返回任意有效斜率。Quality 在上层转换为相应的无定义状态。
- 相关与拟合均使用稳定缩放；尽量复用描述性统计和内部中心化核。不得把相似性直接解释为故障。
- 原直接归一化互相关中的单 lag Pearson 可提取为共享内部计算核，避免重复验证和分配，但必须保留其逐重叠局部缩放行为。

## 4. M2：FFT 逐重叠归一化互相关

### 4.1 公共接口

扩展 `include/msl/signal/cross_covariance.hpp`：

```cpp
std::vector<double> xcorr_normalized_fft(
    std::span<const double> x, std::span<const double> y,
    std::size_t max_lag);
void xcorr_normalized_fft(
    std::span<const double> x, std::span<const double> y,
    std::span<double> output, std::size_t max_lag);

// 补充现有直接法的缓冲区重载
void xcorr_normalized(
    std::span<const double> x, std::span<const double> y,
    std::span<double> output, std::size_t max_lag);
```

保留原 `xcorr_normalized(x,y,max_lag)` 的直接法语义及 `xcov_unbiased` 的既有定义。此次不增加自动选择算法，不改现有默认执行方式。

### 4.2 数学契约

设等长有限输入长度为 N，lag 为 k：

```text
ax = max(k, 0)
by = max(-k, 0)
nk = N - abs(k)
C(k) = Pearson(x[ax:ax+nk], y[by:by+nk])
```

正 lag 表示第一条信号相对第二条延迟；结果索引 `k+max_lag`，顺序为 `[-max_lag,...,0,...,+max_lag]`，长度 `2*max_lag+1`。

- `N>=2`，`0<=max_lag<=N-2`，支持 `max_lag=0`。
- 逐 lag 使用真实重叠样本重新归一化。FFT 零填充只用于乘积和，不进入均值及方差计算。
- 局部零方差返回 NaN；非法尺寸、非有限输入、输出长度不匹配抛出异常。
- 检查 `2*N-1`、FFT长度、输出长度及后端索引范围，防止整数溢出和越界。

### 4.3 实现要求

1. 在保持精度的前提下，对每列中心化、缩放，计算线性互相关的乘积和。FFT 长度至少为 `2*N-1`，复乘采用 `X*conj(Y)`，核对 IFFT 归一化及负 lag 索引。
2. 通过前缀和、平方和取得各真实重叠段的统计矩，计算 `C=(P-Sx*Sy/nk)/sqrt(Vx*Vy)`，其中 `Vx=Qx-Sx²/nk`，`Vy` 同理。
3. 对消减严重、局部方差过小、相关值明显越界或其他不可靠结果，使用原始重叠数据调用稳定直接 Pearson 回退；不得仅凭全段缩放后的常值判断掩盖局部仍可表示的变化。
4. 仅对舍入误差导致的轻微越界进行截断。数值回退判据应有依据并在实现记录中说明；Python 的相对方差判据可作参考，不作为唯一必要条件。
5. 复用现有 FFT/IFFT 与直接法，避免整条相关曲线重复直接计算。常规复杂度约 `O(N log N + max_lag)`，回退部分另计。

峰值筛选、竞争峰、时移估计、多尺度方案、固定支持改善量及测站关系不在 MSL 中实现。

## 5. M3：窗函数及 Welch 参数扩展

### 5.1 窗函数

在 `window.hpp` 增加统一枚举及显式重载：

```cpp
enum class WindowMode { Symmetric, Periodic };
std::vector<double> hann_window(std::size_t n, WindowMode mode);
void hann_window(std::span<double> output, std::size_t n,
                 WindowMode mode);
```

Hamming、Blackman 采用相同接口形式；矩形窗保持不变。对称窗分母为 `N-1`，周期窗分母为 `N`；`N=0` 返回空窗，`N=1` 返回 `[1]`，沿用现有边界约定。所有原有窗函数签名及默认对称语义不变。调用者缓冲区必须与请求长度一致。

### 5.2 Welch 参数与单对接口

在 `power_spectral_density.hpp` 新增：

```cpp
enum class DetrendMode { None, Constant };
enum class SpectrumSides { TwoSided, OneSided };
struct welch_options {
    std::size_t segment_length{1024};
    std::size_t noverlap{512};
    std::size_t nfft{0};
    double sampling_rate{1.0};
    DetrendMode detrend{DetrendMode::None};
    SpectrumSides sides{SpectrumSides::TwoSided};
};

std::vector<double> psd_welch(std::span<const double> x,
    std::span<const double> window, const welch_options& options);
void psd_welch(std::span<const double> x, std::span<double> output,
    std::span<const double> window, const welch_options& options);

std::vector<std::complex<double>> cpsd_welch(
    std::span<const double> x, std::span<const double> y,
    std::span<const double> window, const welch_options& options);
void cpsd_welch(std::span<const double> x, std::span<const double> y,
    std::span<std::complex<double>> output,
    std::span<const double> window, const welch_options& options);
```

原有以 `const std::vector<double>& window` 及位置参数调用的函数全部保留，不替换为仅有默认参数的新签名。旧接口在有效输入上仍是双边密度、无逐段去均值、原窗系数。`power_spectrum`、`cross_power_spectrum` 的非归一化单段定义不变。

新重载的参数校验需明确采样率有限且大于零、`L=segment_length>0`、`0<=noverlap<L`、`nfft=0` 表示 L，否则 `nfft>=L`，窗长度为 L 且能量有限、非零，输入等长且至少容纳一完整段。旧接口异常行为的改变仅限明确修复并记录，不无意扩大破坏范围。

### 5.3 数学契约

只使用完整分段，步长 `H=L-noverlap`，段数 `K=1+floor((N-L)/H)`。先按选项去均值，再乘窗，再进行零填充 FFT。双边密度：

```text
Sxy[k] = sum_s(X_s[k] * conj(Y_s[k])) / (K * fs * sum(w[n]^2))
Sxx[k] = sum_s(abs(X_s[k])^2)       / (K * fs * sum(w[n]^2))
```

单边密度保留 `floor(nfft/2)+1` 点。DC 不加倍；偶数 nfft 的 Nyquist 不加倍；其余正频率点加倍。奇数 nfft 的末点是正频率，必须加倍。单边频率轴 `f[k]=k*fs/nfft`；双边采用 MSL 原有 FFT 频率轴的未移位排列，明确偶数 Nyquist 的标注约定。输出尺寸按实际谱形式校验。

CPSD 符号固定为 `X*conj(Y)`。与 SciPy `csd(x,y)` 对照时取共轭或交换输入顺序；不得改变 MSL 约定。

建议使用稳定分段中心化及缩放处理动态范围。旧 Welch 的无去均值语义不得被新实现覆盖。PSD(x) 不再重复计算相同分段的两次 FFT。若统一内部核，先验证旧接口对照，再替换实现。

### 5.4 有限范围修复

当前 `detrend(data,result,n)` 的无显式横坐标重载在 `n==0` 后仍进入多项式拟合。允许补充提前返回并使用稳定中心化，以实现已声明的去均值行为。保持原接口及非零阶算法，不扩大重构；单独记录该数值行为修复。

## 6. M4：多通道共享 Welch

### 6.1 数据模型与公共接口

采用二维矩阵组织，不新增张量容器：

```cpp
struct welch_result {
    std::vector<double> frequencies;
    matrix::matrixd psd;
    matrix::matrixc cpsd;
    std::vector<std::array<std::size_t, 2>> pairs;
    std::size_t segment_count{};
    std::size_t segment_length{};
    std::size_t nfft{};
};

welch_result welch(matrix::const_matrixd_view data,
    std::span<const std::array<std::size_t, 2>> pairs,
    std::span<const double> window, const welch_options& options);

welch_result welch(std::span<const std::span<const double>> columns,
    std::span<const std::array<std::size_t, 2>> pairs,
    std::span<const double> window, const welch_options& options);
```

- 输入为 N×m 或 m 条等长列视图；局部非连续列可通过列视图调用，无需拼接复制完整矩阵。
- PSD 为 Nf×m；CPSD 为 Nf×p；`pairs[j]` 对应 CPSD 第 j 列。复互谱遵循有序对 `i,j` 的 `Xi*conj(Xj)`，索引从0开始。
- 空 `pairs` 明确表示仅计算自谱；不隐式生成全部互谱。全对由调用者显式提供。建议保留请求顺序，允许反向、重复及对角对（如接受对角对，应与 PSD 一致）；若最终采用更严格约束，应在接口定型时记录并验证。
- 无通道、长度不一致、越界对、非法参数等应在计算前明确拒绝。`p=0` 时 CPSD 逻辑形状为 Nf×0，核对现有矩阵空维支持，不为此新增容器。
- 返回结果自持有数据，不保存对输入的借用引用。两个重载共享内部核。

### 6.2 计算过程

对相同时间支持及相同分段配置：每段每通道仅执行一次 FFT；累加各自谱及请求的互谱；最后进行统一密度归一化及单双边处理。

优先按段复用工作缓冲，避免默认缓存整段记录全部 FFT 帧或生成完整 Nf×m×m 数组。必要时在单次调用内复用 `Eigen::FFT<double>` 实例，不引入全局可变状态。

MSL 不负责确定共同支持、自动选择 40/20/10/5 s、不同通道的缺段、频带筛选或预算。调用方必须保证列视图已使用同一时间支持及采样轴。

### 6.3 动态范围及缩放策略

原有及新增 PSD/CPSD 单对接口默认返回实际物理尺度的密度。内部可先稳定缩放，再安全恢复，避免中间乘积溢出。对合法但实际密度不可表示的极端输入，应有明确结果语义，不输出虚假零值或有限结果。

Python Quality 的谱计算保留归一化谱及通道尺度，以便在极端幅值下仍可计算无量纲关系。本轮建议在 M4 验证其必要性：如仅返回物理谱会丢失 Quality 所需的相干信息，应在综合 `welch` 接口中增加显式归一化输出选项及尺度字段（默认关闭），定义 `Sij = ai*aj*Sij_normalized`。零列可用正尺度1并保留零谱。若延后该公共扩展，须说明极端数据下的限制及后续 Quality 侧适配方案，不得宣称物理谱覆盖了全部动态范围。该扩展不改变已确认的旧接口。

## 7. M5：MSC 相干与内部优化

新增 `signal/coherence.hpp` 并纳入 `signal.hpp`：

```cpp
std::vector<double> magnitude_squared_coherence(
    std::span<const double> pxx, std::span<const double> pyy,
    std::span<const std::complex<double>> pxy);
void magnitude_squared_coherence(
    std::span<const double> pxx, std::span<const double> pyy,
    std::span<const std::complex<double>> pxy,
    std::span<double> output);
```

定义 `MSC=|Sxy|²/(Sxx*Syy)`。计算采用稳定的范数和除法次序，避免直接平方与功率乘积导致不必要的溢出、下溢。长度必须匹配；非有限或负自谱按新接口明确拒绝；零功率频点返回 NaN。对仅由舍入引起的轻微超过1可截断，明显不满足谱约束的频点应明确标为无定义（NaN）或按统一输入错误契约拒绝，并记录选定规则，不静默钳制为1。

纯谱数组接口不判断 Welch 段数。单段非零功率可形式上得到 MSC=1；是否具有足够统计支持由 Quality 根据 `segment_count` 判断。不同时间支持的谱不可混用，此项由调用者保证。

不新增频带积分复相关、圆周相位拟合、峰值策略、结构物理分析等业务逻辑。FFT 工作空间、减少临时分配等优化仅在性能验证发现价值时实施；保持原 FFT 公共接口。

## 8. 模块文件与构建调整

建议涉及以下文件（允许必要的内部拆分）：

```text
include/msl/statistics.hpp                        [新增]
include/msl/statistics/{descriptive,quantile,correlation,regression}.hpp
include/msl/signal.hpp                            [更新]
include/msl/signal/cross_covariance.hpp            [扩展]
include/msl/signal/window.hpp                      [扩展]
include/msl/signal/power_spectral_density.hpp      [扩展]
include/msl/signal/coherence.hpp                   [新增]
include/msl/signal/fft.hpp                         [按需内部优化]
include/msl/signal/detrend.hpp                     [有限修复]
tests/test_statistics/                            [新增模块目标]
tests/test_signal/                                [补充现有测试]
tests/xmake.lua、.github/workflows/ci.yml         [注册新目标]
docs/statistics.md                                [新增]
docs/signal.md、docs/index.md、docs/developer-guide.md、docs/compatibility.md
```

如 Welch 实现变大，可拆分 `welch.hpp` 或私有辅助头文件，仍保证旧公开头可独立包含。遵循 inline/ODR 要求、现有格式及 psi-header 约定。新头文件应显式包含所需标准库头，不依赖偶然的传递 include。保留嵌入工程只导入 `xmake/products.lua` 的方式，开发测试不得进入产品目标。

## 9. M6：数值验证、兼容及性能验收

### 9.1 测试策略

沿用现有 C++ 测试框架与 Xmake，新增一个 `test_statistics` 目标，信号类测试集中在现有 `test_signal` 中。不为每个接口建立独立目标，不穷举无必要参数组合，不开展视觉测试。可通过少量固定 NumPy/SciPy 参考数值进行独立对照；MATLAB 对照按实际需求使用，不是构建依赖。

| 验证组 | 最少代表性验证内容 |
| --- | --- |
| 统计 | 解析结果、ddof、常值、RMS²=mean²+variance（可表示范围）、极大/极小幅值及大偏置 |
| 分位数 | 奇偶长度、p=0/1、多分位数顺序、稳健统计定义及极端插值 |
| 相关与拟合 | 正反相关、已知比例和偏置、退化输入、残差 RMS |
| FFT 互相关 | 直接法对照、已知正负时移、交换输入、零 lag、局部低方差、极端样本及回退 |
| 窗函数 | 对称旧接口一致、周期定义、0/1点边界 |
| Welch | 有/无去均值、奇偶 nfft、零填充、单双边谱、共轭符号、单段及零功率 |
| 多通道 Welch | 与单对接口一致、矩阵与列视图一致、空对/指定对及顺序、段数与频率轴 |
| MSC | 同一信号、反号/缩放、零功率、非法谱约束及动态范围 |
| 兼容 | 旧函数签名、默认窗/谱定义、代表性已有调用和现有测试回归 |

Welch 需验证密度积分：在相同窗及分段条件下，`sum(Sxx)*df` 与分段加窗能量除以窗能量后的平均值一致（不使用梯形积分替代离散频点求和）。完整共同支持上验证自谱非负、互谱共轭及谱矩阵在舍入容差内半正定。不要对不同支持结果构造此类矩阵。

对于普通尺度的数学夹具，可参考 Quality Q01–Q06 使用 `atol=1e-12, rtol=1e-11` 作为初始数值对照标准；实际应按量纲、规模及参考精度设置容差。极端幅值单独采用尺度归一化、有限性及数学性质验证，不能以固定绝对容差掩盖小量错误。NaN、Inf、整数索引和形状应单独核对。

### 9.2 性能验证

重点记录而非预设加速倍数：

| 项目 | 代表性规模及对照 |
| --- | --- |
| 互相关 | N=10,000、30,000、180,000；短 lag 与宽 lag，例如 5、100（合法范围内）；直接法与 FFT 法 |
| Welch | 小规模与18/30通道；相同分段、窗口、谱形式及互谱请求；逐对与共享FFT |
| 统计 | 单项调用与综合 `describe`；多分位数与逐次调用 |

在同一 Release 构建、同一平台和输入下比较，记录编译器、Eigen、规模、耗时及必要内存指标。少量重复计时，区分冷启动和稳定运行。不能直接以 FFT 次数减少比例作为实际加速倍数；较短 lag 直接法更快不是缺陷。若宽搜或共享谱未获得合理改善，应分析实际瓶颈后做针对性调整。

### 9.3 构建及集成检查

按现有仓库工作方式配置 Xmake，例如 Linux Release：

```sh
xmake f -p linux -m release -y
xmake build test_statistics test_signal
xmake run test_statistics
xmake run test_signal
```

完成后运行既有八个测试目标的回归（信号测试不必重复执行），确认新增目标注册后正常构建。检查一个最小嵌入消费者，仅导入产品定义，能够包含新旧公共头并调用代表性接口。CI 配置同步更新，但没有实际远程运行或 Windows 环境时，不声称已通过这些平台。

## 10. 实施顺序与检查点

| 子阶段 | 内容 | 完成条件 |
| --- | --- | --- |
| M1 | Statistics | 所列接口及稳定数值定义实现，供信号模块复用 |
| M2 | FFT 互相关 | 直接法与新算法独立可调用，符号、边界及回退验证 |
| M3 | 窗及 Welch | 周期窗、显式选项及原有接口兼容 |
| M4 | 多通道 Welch | 共享FFT、二维结果、列视图及段数定义验证 |
| M5 | MSC 与优化 | 通用相干、明确无定义边界，必要的性能优化 |
| M6 | 集成与交付 | 代表性数值/性能记录、回归、文档、版本决策 |

允许各子任务连续完成，不需要为每个子任务单独开启开发周期。发现明确的算法缺陷应先修复再继续依赖该算法的任务；新增能力之外的历史问题记录为后续事项。

## 11. 交付要求与完成判据

交付内容：正式 MSL 头文件、公共 API 文档、必要的测试及构建注册、开发总结（建议 `docs/` 下单独记录本轮实施与验证），包含新增接口、实际数值策略、兼容性决定、测试结果、性能对照及未验证范围。

验收清单：

- [ ] 所列 Statistics、直接/FFT 互相关、周期窗、Welch 新重载、多通道谱及 MSC 均具备正式公共调用路径。
- [ ] 既有接口、默认数学语义、头文件路径与构建方式不发生无说明的破坏性变化。
- [ ] 新接口的输入约束、输出形状、数学公式、符号、单位/量纲、无定义及异常行为均有说明。
- [ ] 多通道谱在共同支持下复用 FFT，不引入张量容器或无条件的全对存储。
- [ ] 新增算法通过少量代表性数值对照，极端输入及退化情况有明确表现。
- [ ] 既有测试回归及嵌入消费者检查完成，实际执行状态如实记录。
- [ ] 有实际性能对照，而非仅有复杂度或理论 FFT 次数估计。
- [ ] `docs/index.md`、Signal/Statistics 文档、开发指南、兼容说明及 CI 目标一致更新。
- [ ] 无 REST 业务逻辑、无新增运行依赖、无无关重构。
- [ ] 记录实际版本、尚待完善的问题及下一阶段建议；若保持兼容，建议将 MSL 升级为 1.1.0。

按项目现有提交习惯组织变更，提交信息简洁，以 `feat:`、`fix:`、`docs:` 等表明性质。无需额外制作发布包或创建远程 tag；是否提交/推送按本地任务授权执行。

## 12. 后续 REST 衔接（不属于本轮实施）

MSL 验收后，单独在 REST `dev` 分支更新 `external/msl` gitlink，核查其实际指向及既有 OMA、FRF、预处理等直接或间接消费者的代表性回归；RR 等模块按实际依赖和影响选择验证。原有 REST 消费者不强制改用新接口，不顺带重构。

之后开展 C++ Quality 的工程重建：保留 `rest_quality` 独立产品及必要外围能力，替换旧核心流程、配置和结果体系，分阶段迁移 Python Quality 4.0 的 A/B 类能力。MSL 只提供通用数值核；Quality 负责通道与 Metadata、有效区间、对象选择、分段策略、物理关系、状态、参考和评价。此次不修改 REST 仓库，不开始 Quality 的正式代码迁移。
