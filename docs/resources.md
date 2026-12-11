# Profile measurement budgets

[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

Use `grid_plan` to inspect the wavelength grids and maximum total samples before
evaluating a model. Pass the same options to `adaptive_measure` to apply that
budget.

```python
import numpy as np
from pfs_methods.profiles import adaptive_measure, grid_plan

limits = {"max_evaluated_points": 6002}
print(grid_plan(**limits))

def model(wavelength):
    return np.exp(-0.5 * ((wavelength - 2800.0) / 3.0)**2)

observables, audit, wavelength, profile = adaptive_measure(
    model, (2700.0, 2900.0), 2800.0, **limits
)
print(audit["termination_reason"], audit["converged"])
print(audit["evaluated_grid_points"], audit["evaluated_points"])
```

This example evaluates grids of 2,001 and 4,001 points, for 6,002 samples in
total. It returns the complete 4,001-point result with `converged=False` and
`termination_reason="max_evaluated_points"`. With the default limits, this
Gaussian reaches consecutive stability at the next, 8,001-point grid.

## Choose the limits

All options are keyword-only. The initial grid contains 2,001 points, and each
refinement bisects its intervals: `next_points = 2 * (points - 1) + 1`.

| Option | Default | Accepted values |
| --- | --- | --- |
| `max_grid_points` | 128001 | Integer from 2001 to 128001; bounds the largest single grid |
| `max_refinements` | 6 | Integer from 0 to 6; excludes the initial grid |
| `max_evaluated_points` | `None` | `None` or an integer of at least 2001; bounds samples summed across model calls |

Use integers for the limits; floats and booleans raise `ValueError`. A limit
between refinement levels ends at the last permitted grid. For example,
`max_grid_points=5000` permits 2,001 and 4,001 points.

Each model call evaluates every point in its grid. Wavelengths repeated at a
finer level count again. The complete default sequence contains
`[2001, 4001, 8001, 16001, 32001, 64001, 128001]`, for at most 254,007 samples.
Actual evaluation ends early when the stability rule is met.

The rule compares changes in peak velocity, centroid velocity, FWHM and line
dispersion. Every change must be strictly below 1 km/s for two consecutive
refinements. The earliest opportunity is the 8,001-point grid, after 14,003
samples. `grid_plan(**limits)["can_meet_stability_rule"]` reports whether the selected
budget permits enough comparisons.

The point limits cover samples supplied to `model_function`. Set limits for an
external fitting backend through its own configuration.

## Read the result

`adaptive_measure` returns the last measurements, the audit, the wavelength
grid and the model profile. Inspect these audit fields:

| Field | Meaning |
| --- | --- |
| `converged` | Whether the retained numerical stability rule was met |
| `termination_reason` | `converged`, `max_refinements`, `max_grid_points` or `max_evaluated_points` |
| `evaluated_grid_points` | Actual grid size for each completed model evaluation |
| `evaluated_points` | Sum of those grid sizes |
| `model_evaluations` | Number of calls to the model |
| `consecutive_stable_steps` | Stable comparisons immediately before stopping |
| `limits` | Validated resource options used for this call |
| `convergence_history` | Changes in the measured velocity quantities at each refinement |

A resource stop returns the last result with `converged=False`. When several
limits prevent further work, the reported reason follows this order:
`max_refinements`, `max_grid_points`, then `max_evaluated_points`. Actual
convergence takes precedence over these reasons.

Read numerical stability alongside `peak_ambiguous`, `fwhm_ambiguous` and the
returned profile. A split half-maximum region or a missing crossing leaves the
FWHM undefined (`NaN`) and its convergence change infinite. Inspect the selected
emission components and measurement window when these flags appear. The
[measurement definitions](methods.md#peak-widths-and-numerical-checks) describe
the finite-window observables.

## Correct invalid inputs

Supply finite positive window bounds in increasing order and a finite positive
reference wavelength, all in Angstrom. The wavelength and profile values must be
real. The model must return a finite
one-dimensional array with one value per grid point. If the window is too
narrow to produce distinct floating-point samples, check its units and spacing.

Invalid options fail before the model runs. An invalid later model result also
raises an error; correct that model before repeating the measurement.

## Command results

`examples.run_methods` exits with status 0 after a converged calculation or a
successful dry run. Status 3 means that files were saved but the stability rule
was unmet; inspect `termination_reason`, the window and ambiguity flags. Status
2 indicates invalid input or configuration, or an existing output directory. Status 1
indicates a file or dependency error. A file-writing error can leave partial
output; use a new directory after correcting the problem.

`--no-plot` skips loading Matplotlib and omits the PNG. It retains the same
profile tables and measurements. Command-line budget options override the
configuration file, and `result.json` records the effective settings and hash.

<a id="japanese"></a>

## 日本語

### プロファイル測定の計算量上限

モデルを評価する前に`grid_plan`で波長格子とサンプル数の合計上限を調べます。同じ設定を`adaptive_measure`に渡すと、その上限で測定します。

```python
import numpy as np
from pfs_methods.profiles import adaptive_measure, grid_plan

limits = {"max_evaluated_points": 6002}
print(grid_plan(**limits))

def model(wavelength):
    return np.exp(-0.5 * ((wavelength - 2800.0) / 3.0)**2)

observables, audit, wavelength, profile = adaptive_measure(
    model, (2700.0, 2900.0), 2800.0, **limits
)
print(audit["termination_reason"], audit["converged"])
print(audit["evaluated_grid_points"], audit["evaluated_points"])
```

この例は2,001点と4,001点の格子、合計6,002サンプルを評価します。最後まで計算した4,001点の結果を返し、`converged=False`、`termination_reason="max_evaluated_points"`になります。既定の上限では、このガウス関数は次の8,001点格子で連続安定条件を満たします。

### 上限を選ぶ

すべてキーワード専用引数です。初期格子は2,001点で、細分化するたびに各区間を二分します：`next_points = 2 * (points - 1) + 1`。

| 引数 | 既定値 | 指定できる値 |
| --- | --- | --- |
| `max_grid_points` | 128001 | 2001〜128001の整数。単一格子の点数上限 |
| `max_refinements` | 6 | 0〜6の整数。初期格子を含まない細分化回数 |
| `max_evaluated_points` | `None` | `None`または2001以上の整数。各モデル呼出しの点数を合計した上限 |

上限には整数を指定します。浮動小数点数と真偽値は`ValueError`になります。細分化段階の途中に上限があれば、直前の許可された格子で止まります。例えば`max_grid_points=5000`では2,001点と4,001点を使います。

モデル呼出しごとに格子の全点を評価するため、より細かい格子に再登場する波長も再度数えます。既定の全系列は`[2001, 4001, 8001, 16001, 32001, 64001, 128001]`、最大254,007サンプルです。安定条件を満たせば早く終了します。

ピーク速度、重心速度、半値全幅（FWHM）、輝線の速度分散の変化を比較します。連続2回の細分化で、すべての変化が厳密に1 km/s未満であることが条件です。最も早く満たせるのは8,001点格子、累計14,003サンプルの時点です。`grid_plan(**limits)["can_meet_stability_rule"]`は、指定上限で必要な比較回数を確保できるかを示します。

この点数制限は`model_function`へ渡すサンプルが対象です。外部フィットバックエンドの上限は、そのバックエンドの設定で指定してください。

### 結果を読む

`adaptive_measure`は最後の測定値、計算記録、波長格子、モデルプロファイルを返します。

| 記録の項目 | 意味 |
| --- | --- |
| `converged` | ここで用いる数値安定条件を満たしたか |
| `termination_reason` | `converged`、`max_refinements`、`max_grid_points`、`max_evaluated_points` |
| `evaluated_grid_points` | 完了した各モデル評価の実際の格子点数 |
| `evaluated_points` | それらの点数の合計 |
| `model_evaluations` | モデル呼出し回数 |
| `consecutive_stable_steps` | 停止直前に連続して安定だった比較回数 |
| `limits` | この呼出しで使った検証済み上限 |
| `convergence_history` | 各細分化における速度の測定量の変化 |

リソース上限で止まると、最後の結果を`converged=False`で返します。複数の制限が次の計算を妨げる場合、停止理由は`max_refinements`、`max_grid_points`、`max_evaluated_points`の順に優先します。実際に収束した場合は収束が優先です。

数値安定性とともに`peak_ambiguous`、`fwhm_ambiguous`、返されたプロファイルを確認してください。半分以上の高さの領域が分離した場合や交点が不足する場合、FWHMは未定義（`NaN`）となり、その収束変化は無限大になります。選択した輝線成分と測定窓を確認します。[測定の定義](methods.md#peak-widths-and-numerical-checks)に有限窓内での定義があります。

### 無効な入力を直す

増加順の有限かつ正の窓の両端と、有限かつ正の基準波長をAngstromで指定します。波長とプロファイルは実数です。モデルは格子点ごとに値を持つ、有限な一次元配列を返す必要があります。窓が狭すぎて浮動小数点で異なる点を作れない場合は、単位と間隔を確認してください。

無効な引数はモデル実行前にエラーになります。後の段階でモデルが無効な結果を返した場合もエラーになるため、モデルを修正してから再測定します。

### コマンドの終了状態

`examples.run_methods`は収束した計算、または成功した事前検査で終了コード0を返します。3はファイルを保存したものの安定条件を満たさなかった状態です。`termination_reason`、窓、曖昧さのフラグを確認します。2は入力・設定の不備または出力ディレクトリの既存、1はファイルまたは依存パッケージの問題です。書込みエラーでは一部だけ出力が残ることがあるため、問題を直した後は新しい出力先を指定します。

`--no-plot`はMatplotlibの読み込みとPNGの生成を省き、同じプロファイル表と測定値を保持します。コマンドラインの上限設定は設定ファイルより優先され、`result.json`には適用後の設定とハッシュを記録します。

<a id="chinese"></a>

## 中文

### 轮廓测量的计算预算

评价模型前，用`grid_plan`查看波长网格和总采样数上限。把相同选项交给`adaptive_measure`，即可按此预算测量。

```python
import numpy as np
from pfs_methods.profiles import adaptive_measure, grid_plan

limits = {"max_evaluated_points": 6002}
print(grid_plan(**limits))

def model(wavelength):
    return np.exp(-0.5 * ((wavelength - 2800.0) / 3.0)**2)

observables, audit, wavelength, profile = adaptive_measure(
    model, (2700.0, 2900.0), 2800.0, **limits
)
print(audit["termination_reason"], audit["converged"])
print(audit["evaluated_grid_points"], audit["evaluated_points"])
```

示例评价2,001点和4,001点网格，共6,002个采样，返回完成计算的4,001点结果，且`converged=False`、`termination_reason="max_evaluated_points"`。默认限制下，该高斯函数会在下一层8,001点网格达到连续稳定条件。

### 选择限制

所有选项均须按关键字传入。初始网格有2,001点，每次细化将区间二分：`next_points = 2 * (points - 1) + 1`。

| 选项 | 默认值 | 允许值 |
| --- | --- | --- |
| `max_grid_points` | 128001 | 2001至128001的整数，限制单层最大网格 |
| `max_refinements` | 6 | 0至6的整数，不含初始网格的细化次数 |
| `max_evaluated_points` | `None` | `None`或至少2001的整数，限制各次模型调用采样数之和 |

限制必须用整数，浮点数和布尔值会引发`ValueError`。若上限处于两层网格之间，计算停在最后允许的网格。例如`max_grid_points=5000`允许2,001点和4,001点。

每次模型调用都评价该层所有点，更细网格重复出现的波长也再次计数。完整默认序列为`[2001, 4001, 8001, 16001, 32001, 64001, 128001]`，最多254,007次采样。达到稳定条件会提前结束。

规则比较峰位速度、重心速度、半高全宽（FWHM）和谱线速度弥散的变化。连续两次细化中，每项变化都须严格小于1 km/s。最早可在8,001点网格、累计14,003次采样时达到。`grid_plan(**limits)["can_meet_stability_rule"]`说明预算是否允许足够的比较。

点数限制覆盖传给`model_function`的采样。外部拟合后端的限制须通过其自身配置设置。

### 阅读结果

`adaptive_measure`返回最后的测量值、计算记录、波长网格和模型轮廓。

| 记录字段 | 含义 |
| --- | --- |
| `converged` | 是否满足保留的数值稳定规则 |
| `termination_reason` | `converged`、`max_refinements`、`max_grid_points`或`max_evaluated_points` |
| `evaluated_grid_points` | 每次已完成模型评价的实际网格大小 |
| `evaluated_points` | 这些网格点数的总和 |
| `model_evaluations` | 模型调用次数 |
| `consecutive_stable_steps` | 停止前连续稳定比较的次数 |
| `limits` | 此次调用实际使用、经过验证的资源选项 |
| `convergence_history` | 每次细化时各速度测量量的变化 |

触及资源上限会返回最后结果及`converged=False`。若多个限制同时阻止下一步，停止原因依次优先为`max_refinements`、`max_grid_points`、`max_evaluated_points`；真正达到收敛则优先报告收敛。

结合`peak_ambiguous`、`fwhm_ambiguous`和返回的轮廓阅读数值稳定性。若半高区域分裂或缺少交点，FWHM未定义（`NaN`），其收敛变化为无穷。出现这些标志时，检查所选发射成分和测量窗口。[测量定义](methods.md#peak-widths-and-numerical-checks)说明有限窗口测量量。

### 修正无效输入

窗口两端须有限、为正、按增大顺序排列，参考波长也须有限且为正，单位均为埃。波长和轮廓须为实数。模型必须返回每个网格点对应一个有限值的一维数组。若窗口过窄，无法产生浮点表示下互不相同的采样点，应检查单位和间隔。

无效选项会在模型运行前报错；后续模型结果无效也会报错，应先修正模型再测量。

### 命令结果

`examples.run_methods`在计算收敛或预检查成功时以0退出。状态3表示文件已保存但未满足稳定规则，应查看`termination_reason`、窗口和歧义标志。状态2表示输入或配置无效，或者输出目录已存在；状态1表示文件或依赖错误。写文件出错可能留下部分输出，修正后应使用新目录。

`--no-plot`跳过加载Matplotlib和生成PNG，保留相同轮廓表与测量值。命令行预算选项覆盖配置文件，`result.json`记录实际设置及哈希。
