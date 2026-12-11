# Spectral methods

[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

## Prepare observed pixels

Supply aligned wavelength, flux density, variance and mask arrays. `prepare_pixels` retains rows with finite positive wavelength, finite flux, finite positive variance and no caller-selected rejection bits. It returns those rows in their original order, with the original-length Boolean selector and quality counts. See [input preparation](input-quality.md) for accepted types and units.

The backend input uses observed-frame vacuum wavelengths in Angstrom and F_lambda scaled to `1e-17 erg s^-1 cm^-2 Angstrom^-1`. The conversion uses `1 nJy = 1e-32 erg s^-1 cm^-2 Hz^-1` and

```text
wavelength_A = wavelength_nm * 10
F_lambda = flux_njy * 1e-32 * 2.99792458e18 / wavelength_A**2
```

Apply the same linear conversion to `sqrt(variance_njy2)` to obtain one-sigma errors. Integrating a flux density over wavelength requires this F_nu-to-F_lambda conversion first.

## Configure a fit

Install PyQSOFit and supply the parameter and template files required by that installation. Load your prepared arrays and call the adapter with explicit settings:

```python
import numpy as np
from pfs_methods.fitting import fit_and_measure

with np.load("artifacts/prepared_pixels/prepared_pixels.npz", allow_pickle=False) as source:
    pixels = {name: source[name] for name in
              ("wavelength_obs_A", "flux_obs_scaled", "sigma_obs_scaled")}

configuration = {
    "parameter_file": "local_fit/qsopar.fits",
    "fit_range_A": [1970, 3400],
    "science_window_A": [2700, 2900],
    "reference_A": 2798.75,
    "science_prefixes": ["MgII_br1", "MgII_br2"],
    "fit_arguments": {"Fe_uv_op": True, "poly": False, "BC": False},
    "resources": {"max_evaluated_points": 254007},
}
result = fit_and_measure(pixels, z_initial=1.0, configuration=configuration)
print(result["component_membership"])
print(result["observables"], result["grid_convergence"])
```

Replace the local parameter path, redshift, windows, component prefixes and Fit arguments for your spectrum and backend version. The parameter file above is a user-supplied file. The initial redshift defines the initial-rest coordinate, `wavelength_obs_A / (1 + z_initial)`. Both windows use that coordinate; the science window must lie within the fitting range. The backend receives observed-frame arrays.

Supply at least three retained pixels in strictly increasing wavelength order, including at least three within the fitting range. Reorder all aligned arrays together before calling the adapter. It checks array structure, finite values, positive wavelengths/errors and configuration fields before constructing the backend.

The adapter calls `QSOFit(...)` and `Fit(...)`. It sets `wave_range` from `fit_range_A`, `param_file_name` from the local parameter file and `epsilon_jitter=0`; these keys are reserved in `fit_arguments`. Other Fit arguments pass through to your backend. Resource limits apply to profile measurement after the fit; configure the backend's own iteration or sampling limits through its supported arguments.

## Select the broad profile

A model can contain continuum, Fe emission, broad components and narrow components. `broad_profile` sums the explicitly selected broad-component prefixes using

```text
sum(scale * exp(-0.5 * ((ln(wavelength_A) - center_log) / sigma_log)**2))
```

A component's centre is in natural-log Angstrom and its sigma is in log-wavelength units. The sum retains the original density expression, without a `1 / wavelength` factor. The broad Mg II measurement uses this sum after continuum/Fe treatment. Narrow Mg II is kept outside the selected broad profile.

The component list returned with the measurements lets you check which fitted terms entered the sum. Incomplete, complex or invalid selected parameters raise an error. Inspect residuals, parameter boundaries and alternative component choices when assessing a fitted spectrum.

## Peak, widths and numerical checks

`profile_observables` clips negative profile samples to zero, locates the global maximum, and measures moments and cumulative-profile quantiles over the supplied finite wavelength window. The input profile must already contain the intended emission components.

`adaptive_measure` begins with 2,001 points. It refines the grid until changes in peak velocity, centroid velocity, FWHM and line dispersion are strictly below 1 km/s for two consecutive comparisons, or a resource limit stops further refinement. The result records the actual grids and stopping reason. [Resource controls](resources.md) give the defaults and budget settings.

A split half-maximum region or a crossing outside the window leaves FWHM undefined even when the peak is available. Python results use `NaN` for an undefined width; the example's strict JSON uses `null` and lists the affected paths in `undefined_fields`. The ambiguity flags remain available. A budget stop saves the last complete grid with `converged: false`.

Grid stability measures numerical resolution. Estimate observational uncertainty and model sensitivity separately. `fwhm_observed_kms` retains the source field name and includes instrumental broadening. Profile area has the input backend's density unit integrated over Angstrom; the constructed example uses arbitrary units.

## Relative line coordinates

The retained formulas use vacuum reference wavelengths 2798.75 Angstrom for blended Mg II and 5008.240 Angstrom for [O III]:

```text
1 + z_MgII = lambda_MgII_peak_observed / 2798.75
1 + z_core = lambda_OIII_core_observed / 5008.240
1 + z_proxy = (1 + z_core) / (1 - 37 / c_kms)
delta_v = c_kms * ((1 + z_MgII) / (1 + z_proxy) - 1)
```

Negative delta_v means a Mg II blueshift relative to the proxy. The -37 km/s correction is the prior-literature population mean adopted in the research. An individual narrow-line core can differ from that mean. The code also returns a relativistic Doppler alternative for comparing conventions.

Check the broad-line measurement and chosen narrow-line reference before interpreting their velocity difference. Conditional measurement scatter, tracer population scatter and model sensitivity require separate estimates.

## Sky-pixel sensitivity

`sky_mask` ranks supplied sky F_nu values within the caller's valid-pixel context and excludes values at or above the 95th percentile. It leaves neighbouring pixels unchanged. Equal values at the threshold can exclude more than five percent; an all-equal array is covered by a test.

Keep the resulting exclusion mask aligned with the original pixel rows when setting up a sensitivity comparison. The example plots selection on constructed pixels; fitting a masked spectrum requires the corresponding fitting configuration.

## Catalogue geometry

The spherical-separation helper uses the haversine expression, clips the floating-point argument to [0, 1] and returns pairwise separations in arcseconds. `np.where(separation <= radius_arcsec)` retains every positional candidate within the chosen radius.

Check identifier uniqueness, multiplicity and coordinate definitions when interpreting those candidates. Physical association and false-match probability require additional analysis.

<a id="japanese"></a>

## 日本語

### 観測画素を準備する

対応する波長、フラックス密度、分散、マスクの配列を入力します。`prepare_pixels`は波長が有限かつ正、フラックスが有限、分散が有限かつ正で、呼出し側が指定した除外ビットを持たない行を保持します。元の順序でそれらの行を返し、元の長さの真偽値選択配列と品質件数も返します。[入力の準備](input-quality.md)に型と単位を示しています。

バックエンドには観測系の真空波長をAngstromで、F_lambdaを`1e-17 erg s^-1 cm^-2 Angstrom^-1`にスケール変換して渡します。`1 nJy = 1e-32 erg s^-1 cm^-2 Hz^-1`として次を使います。

```text
wavelength_A = wavelength_nm * 10
F_lambda = flux_njy * 1e-32 * 2.99792458e18 / wavelength_A**2
```

`sqrt(variance_njy2)`にも同じ線形変換を適用し、1σ誤差を得ます。波長についてフラックス密度を積分する前に、F_nuからF_lambdaへの変換が必要です。

### フィットを設定する

PyQSOFitを導入し、その版が必要とするパラメーターとテンプレートのファイルを用意します。準備した配列を読み、明示した設定でアダプターを呼びます。

```python
import numpy as np
from pfs_methods.fitting import fit_and_measure

with np.load("artifacts/prepared_pixels/prepared_pixels.npz", allow_pickle=False) as source:
    pixels = {name: source[name] for name in
              ("wavelength_obs_A", "flux_obs_scaled", "sigma_obs_scaled")}

configuration = {
    "parameter_file": "local_fit/qsopar.fits",
    "fit_range_A": [1970, 3400],
    "science_window_A": [2700, 2900],
    "reference_A": 2798.75,
    "science_prefixes": ["MgII_br1", "MgII_br2"],
    "fit_arguments": {"Fe_uv_op": True, "poly": False, "BC": False},
    "resources": {"max_evaluated_points": 254007},
}
result = fit_and_measure(pixels, z_initial=1.0, configuration=configuration)
print(result["component_membership"])
print(result["observables"], result["grid_convergence"])
```

ローカルのパラメーターファイル、赤方偏移、各窓、成分の接頭辞、Fit引数を、自分のスペクトルとバックエンドの版に合わせて変更します。例のパラメーターファイルは利用者が用意するものです。初期赤方偏移は初期静止系座標`wavelength_obs_A / (1 + z_initial)`を定めます。フィット範囲と測定窓は両方ともこの座標を使い、測定窓をフィット範囲に含めます。バックエンドには観測系配列を渡します。

保持画素は厳密な波長増加順で3点以上、かつフィット範囲内にも3点以上必要です。並べ替えるときは対応する全配列を一緒に並べ替えてください。アダプターはバックエンド構築前に配列構造、有限値、正の波長・誤差、設定項目を検査します。

アダプターは`QSOFit(...)`と`Fit(...)`を呼びます。`fit_range_A`から`wave_range`、ローカルファイルから`param_file_name`を設定し、`epsilon_jitter=0`とします。これらのキーは`fit_arguments`では予約されています。他のFit引数はそのままバックエンドへ渡します。リソース上限はフィット後のプロファイル測定に適用するもので、バックエンド自身の反復・サンプリング上限は、その対応引数で指定します。

### 広輝線プロファイルを選ぶ

モデルには連続光、Fe、広輝線、狭輝線の成分が含まれます。`broad_profile`は明示した広輝線成分の接頭辞を使い、次の和を計算します。

```text
sum(scale * exp(-0.5 * ((ln(wavelength_A) - center_log) / sigma_log)**2))
```

成分の中心はAngstromの自然対数、sigmaは対数波長の単位です。和は元の密度表現を保持し、`1 / wavelength`因子を加えません。Mg II広輝線の測定には連続光・Fe処理後のこの和を使い、Mg IIの狭輝線成分は含めません。

測定値とともに返す成分一覧で、どのフィット項が和に入ったかを確認できます。選択パラメーターが不完全、複素数、または無効ならエラーです。フィットの評価では残差、パラメーター境界、異なる成分選択を確認してください。

### ピーク、幅、数値検査

`profile_observables`はプロファイルの負のサンプルをゼロに切り上げ、全体の最大値を求め、指定した有限波長窓内でモーメントと累積プロファイルの分位点を測ります。入力プロファイルには、測りたい発光成分をあらかじめ含めてください。

`adaptive_measure`は2,001点から開始します。ピーク速度、重心速度、半値全幅（FWHM）、輝線の速度分散の変化が連続2回の比較でいずれも厳密に1 km/s未満になるまで、またはリソース上限に達するまで格子を細分化します。実際の格子と停止理由を記録します。[リソース制御](resources.md)に既定値と設定を示しています。

半分以上の高さの領域が分かれる場合や、交点が窓の外にある場合、ピークが得られてもFWHMは未定義です。Pythonでは`NaN`、実行例の厳密なJSONでは`null`を使い、対象のパスを`undefined_fields`に列挙します。曖昧さのフラグは保持します。上限停止では最後まで評価した格子を`converged: false`で保存します。

格子の安定性が示すのは数値分解能です。観測の不確かさとモデル感度は別に見積もります。`fwhm_observed_kms`は元のフィールド名を保持し、装置による幅の広がりも含みます。プロファイル面積の単位は、バックエンドの入力密度単位をAngstromで積分したものです。人工入力例は任意単位です。

### 輝線間の相対座標

ここで用いる式では、混合したMg IIの基準真空波長2798.75 Angstromと、[O III]の5008.240 Angstromを使います。

```text
1 + z_MgII = lambda_MgII_peak_observed / 2798.75
1 + z_core = lambda_OIII_core_observed / 5008.240
1 + z_proxy = (1 + z_core) / (1 - 37 / c_kms)
delta_v = c_kms * ((1 + z_MgII) / (1 + z_proxy) - 1)
```

負の`delta_v`はこの参照に対するMg IIの青方偏移です。−37 km/sの補正は、研究で採用した先行文献の母集団平均であり、個々の狭輝線コアはこの平均からずれることがあります。規約の比較用に、相対論的ドップラー速度も返します。

速度差を解釈する前に、広輝線の測定と選択した狭輝線基準を確認してください。条件付きの測定ばらつき、基準天体集団のばらつき、モデル感度は別に見積もる必要があります。

### 夜天光画素の感度検討

`sky_mask`は呼出し側が定めた有効画素の範囲で、入力された夜天光F_nuを順位付けし、95百分位以上の値を除外します。隣接画素は変更しません。しきい値と同じ値が複数あれば5%を超えて除外する場合があります。全値が等しい配列もテストしています。

感度比較を設定するときは、除外マスクと元の画素行の対応を保ってください。実行例が示すのは人工画素の選択で、マスク後のスペクトルをフィットするには対応するフィット設定が必要です。

### カタログの幾何

球面離角の補助関数はhaversine式を使い、浮動小数点の引数を[0, 1]に制限し、天体間の離角を秒角で返します。`np.where(separation <= radius_arcsec)`は指定半径内の位置候補をすべて保持します。

候補の解釈では識別子の一意性、多重対応、座標の定義を確認してください。物理的な関連や誤対応の確率には別の解析が必要です。

<a id="chinese"></a>

## 中文

### 准备观测像素

提供对齐的波长、流量密度、方差和掩码数组。`prepare_pixels`保留波长有限且为正、流量有限、方差有限且为正，并且不含调用方指定排除位的行。它按原顺序返回这些行，并给出原长布尔选择数组及质量计数。接受的类型和单位见[输入准备](input-quality.md)。

后端输入使用以埃为单位的观测系真空波长，以及缩放为`1e-17 erg s^-1 cm^-2 Angstrom^-1`的F_lambda。转换采用`1 nJy = 1e-32 erg s^-1 cm^-2 Hz^-1`及：

```text
wavelength_A = wavelength_nm * 10
F_lambda = flux_njy * 1e-32 * 2.99792458e18 / wavelength_A**2
```

对`sqrt(variance_njy2)`应用相同线性转换，得到一倍标准差误差。按波长积分流量密度之前，须先完成F_nu至F_lambda转换。

### 配置拟合

安装PyQSOFit，提供该安装版本需要的参数和模板文件。加载准备好的数组，明确设置后调用适配器：

```python
import numpy as np
from pfs_methods.fitting import fit_and_measure

with np.load("artifacts/prepared_pixels/prepared_pixels.npz", allow_pickle=False) as source:
    pixels = {name: source[name] for name in
              ("wavelength_obs_A", "flux_obs_scaled", "sigma_obs_scaled")}

configuration = {
    "parameter_file": "local_fit/qsopar.fits",
    "fit_range_A": [1970, 3400],
    "science_window_A": [2700, 2900],
    "reference_A": 2798.75,
    "science_prefixes": ["MgII_br1", "MgII_br2"],
    "fit_arguments": {"Fe_uv_op": True, "poly": False, "BC": False},
    "resources": {"max_evaluated_points": 254007},
}
result = fit_and_measure(pixels, z_initial=1.0, configuration=configuration)
print(result["component_membership"])
print(result["observables"], result["grid_convergence"])
```

根据实际光谱和后端版本替换本地参数路径、红移、窗口、成分前缀和Fit参数。示例中的参数文件由使用者提供。初始红移定义初始静止系坐标`wavelength_obs_A / (1 + z_initial)`；两个窗口都使用这个坐标，测量窗口必须位于拟合范围内。后端接收观测系数组。

须至少保留三个按波长严格递增的像素，其中至少三个处于拟合范围内。重排行序时，须同步重排所有对齐数组。适配器在构建后端前检查数组结构、有限值、正波长和正误差，以及配置字段。

适配器调用`QSOFit(...)`和`Fit(...)`，根据`fit_range_A`设置`wave_range`，根据本地参数文件设置`param_file_name`，并设置`epsilon_jitter=0`；这些键在`fit_arguments`中为保留项。其他Fit参数直接传给后端。资源限制作用于拟合后的轮廓测量，后端自身的迭代或采样限制应通过其支持的参数设置。

### 选择宽线轮廓

模型可包含连续谱、Fe发射、宽线成分和窄线成分。`broad_profile`按明确选定的宽线成分前缀求和：

```text
sum(scale * exp(-0.5 * ((ln(wavelength_A) - center_log) / sigma_log)**2))
```

成分中心的单位为埃的自然对数，sigma使用对数波长单位。总和保留原密度表达式，不增加`1 / wavelength`因子。Mg II宽线测量使用连续谱和Fe处理后的该总和；窄Mg II不进入所选宽线轮廓。

测量结果附带成分列表，便于检查哪些拟合项进入总和。所选参数不完整、为复数或无效时会报错。判断拟合光谱时，应检查残差、参数边界及其他成分选择。

### 峰位、宽度和数值检查

`profile_observables`将负轮廓采样裁为零，定位全局最大值，并在提供的有限波长窗口中测量矩和累积轮廓分位数。输入轮廓应已经包含拟测量的发射成分。

`adaptive_measure`从2,001点开始细化网格，直至峰位速度、重心速度、半高全宽（FWHM）和谱线速度弥散在连续两次比较中的变化均严格小于1 km/s，或者触及资源限制。结果记录实际网格和停止原因。[资源控制](resources.md)给出默认值与预算设置。

半高区域分裂或交点位于窗口外时，即使峰位可用，FWHM仍未定义。Python结果用`NaN`，示例的严格JSON用`null`，并在`undefined_fields`中列出对应路径；歧义标志仍保留。预算停止时，保存最后一个完整评价的网格，并标`converged: false`。

网格稳定衡量数值分辨率；观测不确定度和模型敏感性须分别估计。`fwhm_observed_kms`保留原字段名，包含仪器展宽。轮廓面积的单位为输入后端密度单位对埃的积分；构造示例使用任意单位。

### 谱线相对坐标

保留的公式采用混合Mg II的真空参考波长2798.75埃，以及[O III]的5008.240埃：

```text
1 + z_MgII = lambda_MgII_peak_observed / 2798.75
1 + z_core = lambda_OIII_core_observed / 5008.240
1 + z_proxy = (1 + z_core) / (1 - 37 / c_kms)
delta_v = c_kms * ((1 + z_MgII) / (1 + z_proxy) - 1)
```

负`delta_v`表示Mg II相对于此参照蓝移。−37 km/s修正是研究采用的前人文献总体均值，单个窄线核心可能偏离该均值。代码也返回相对论多普勒替代速度，用于比较不同约定。

解释速度差前，应检查宽线测量和所选窄线参照。给定条件下的测量散布、示踪物总体散布和模型敏感性须分别估计。

### 天空光像素敏感性

`sky_mask`在调用方规定的有效像素范围中，对提供的天空光F_nu排序，排除达到或超过第95百分位的值，不改变相邻像素。阈值处相同值可能使排除比例超过5%；测试也覆盖所有值相同的数组。

设置敏感性比较时，应保持排除掩码与原始像素行对齐。示例展示的是构造像素的选择；拟合加掩码后的光谱，还需要对应拟合配置。

### 星表几何

球面角距离辅助函数使用haversine公式，将浮点参数限制在[0, 1]，以角秒返回两两角距离。`np.where(separation <= radius_arcsec)`保留给定半径内全部位置候选。

解释候选时，应检查标识符唯一性、多重对应和坐标定义。物理关联及误匹配概率需要进一步分析。
