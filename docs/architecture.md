# From local arrays to a line measurement

[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

## Choose an entry point

Run `examples.run_methods` to inspect a constructed profile and sky-selection example. Use `--dry-run` to check its configuration and grid plan first. Run `examples.check_pixels` to inspect a local NPZ file and prepare its pixel arrays. Pass the prepared arrays and explicit fit settings to `fit_and_measure` when a local PyQSOFit installation and parameter/template files are available.

```mermaid
flowchart LR
  A[Local NPZ or supplied arrays] --> B[Check array sizes and pixel quality]
  B --> C[Convert units and preserve row selector]
  C --> D[Fit with local backend and explicit settings]
  D --> E[Sum selected broad components]
  E --> F[Measure within the permitted grids]
  F --> G[Peak, widths and stopping reason]
  H[Supplied valid-context sky array] --> I[Percentile exclusion mask]
  G --> J[Relative velocity calculation]
  K[Supplied narrow-line reference] --> J
```

## Responsibilities

| Operation | Implementation | Result |
| --- | --- | --- |
| Configuration checks | `configuration.py` | Validated windows, components and resource limits |
| Local NPZ checks | `local_input.py` | Bounded numeric arrays with named units |
| Pixel selection and conversion | `spectral_input.py` | Selected observed-frame wavelengths, scaled flux and errors, original-row selector and quality counts |
| Backend calls | `fitting.py`, `fit_and_measure` | Fitted parameters from explicitly supplied context |
| Component reconstruction | `fitting.py`, `broad_profile` | Sum of components selected by parameter-name prefixes |
| Profile measurement | `profiles.py` | Finite-window measurements, ambiguity flags, actual grid work and stopping reason |
| Relative coordinates | `coordinates.py` | Velocities under the documented reference convention |
| Sky selection | `sky_selection.py` | Exclusion mask and percentile threshold |
| Catalogue geometry | `catalog_geometry.py` | Pairwise angular separations |

## Inspect a result

The constructed example reads `methods_config.json`, builds broad and narrow emission components, and creates noisy pixels using the configured random seed. Follow a value in the plot through the profile or pixel table to `result.json`, which records the effective settings and calculation work. Change one component, window or resource setting for the next comparison and choose a new output path.

The quality-check command saves `prepared_pixels.npz` and `quality.json` when an output directory is requested. `input_valid_mask_all` links each retained pixel to its original row. Keep this selector when comparing exclusions with other arrays from the same input.

<a id="japanese"></a>

## 日本語

### ローカル配列から輝線測定まで

`examples.run_methods`で人工プロファイルと夜天光選択の例を確認できます。まず`--dry-run`で設定と格子計画を検査します。`examples.check_pixels`はローカルNPZを確認し、画素配列を準備します。ローカルPyQSOFitとパラメーター・テンプレートファイルがある場合は、準備した配列と明示的な設定を`fit_and_measure`に渡します。

```mermaid
flowchart LR
  A[ローカルNPZまたは入力配列] --> B[配列サイズと画素品質を検査]
  B --> C[単位変換と元の行の選択配列を保持]
  C --> D[ローカルバックエンドと明示設定でフィット]
  D --> E[選択した広輝線成分を加算]
  E --> F[許可された格子で測定]
  F --> G[ピークと幅と停止理由]
  H[呼出し側が有効画素とフィット窓に合わせて用意した夜天光配列] --> I[百分位の除外マスク]
  G --> J[相対速度の計算]
  K[入力した狭輝線の基準] --> J
```

| 操作 | 実装 | 結果 |
| --- | --- | --- |
| 設定の検査 | `configuration.py` | 検証済みの窓、成分、リソース上限 |
| ローカルNPZの検査 | `local_input.py` | 単位を指定し、サイズを制限した数値配列 |
| 画素選択と変換 | `spectral_input.py` | 選択した観測系波長、スケール変換したフラックスと誤差、元の行の選択配列、品質件数 |
| バックエンド呼出し | `fitting.py`、`fit_and_measure` | 明示した条件でのフィットパラメーター |
| 成分再構成 | `fitting.py`、`broad_profile` | パラメーター名の接頭辞で選択した成分の和 |
| プロファイル測定 | `profiles.py` | 有限窓内の測定量、曖昧さのフラグ、実際の格子計算量、停止理由 |
| 相対座標 | `coordinates.py` | 記載した基準規約による速度 |
| 夜天光の選択 | `sky_selection.py` | 除外マスクと百分位しきい値 |
| カタログの幾何 | `catalog_geometry.py` | 天体間の離角 |

人工入力の例は`methods_config.json`を読み、広輝線と狭輝線の成分を作り、設定した乱数シードでノイズ入り画素を生成します。図の値をプロファイル表または画素表と照合し、適用後の設定と計算量を記録した`result.json`まで確認できます。次の比較では成分、窓、リソース設定のいずれかを変更し、新しい出力先を指定してください。

品質検査コマンドは、出力先を指定した場合に`prepared_pixels.npz`と`quality.json`を保存します。`input_valid_mask_all`は保持した各画素を元の行と対応付けます。同じ入力の他の配列と除外を比較するときも、この選択配列を保持してください。

<a id="chinese"></a>

## 中文

### 从本地数组到谱线测量

运行`examples.run_methods`查看构造轮廓及天空光选择示例，先用`--dry-run`检查配置和网格计划。运行`examples.check_pixels`检查本地NPZ文件并准备像素数组。本地PyQSOFit及参数、模板文件就绪后，向`fit_and_measure`提供准备好的数组与明确拟合设置。

```mermaid
flowchart LR
  A[本地NPZ或提供的数组] --> B[检查数组大小和像素质量]
  B --> C[转换单位并保留原行选择数组]
  C --> D[使用本地后端和明确配置拟合]
  D --> E[合计所选宽线成分]
  E --> F[在允许的网格中测量]
  F --> G[峰位和宽度及停止原因]
  H[调用方按有效像素和拟合窗口准备的天空光数组] --> I[百分位排除掩码]
  G --> J[相对速度计算]
  K[提供的窄线参照] --> J
```

| 操作 | 实现 | 结果 |
| --- | --- | --- |
| 配置检查 | `configuration.py` | 已验证的窗口、成分和资源上限 |
| 本地NPZ检查 | `local_input.py` | 有大小限制、单位明确的数值数组 |
| 像素选择与转换 | `spectral_input.py` | 所选观测系波长、缩放后流量和误差、原行选择数组及质量计数 |
| 后端调用 | `fitting.py`、`fit_and_measure` | 明确输入条件下的拟合参数 |
| 成分重建 | `fitting.py`、`broad_profile` | 按参数名前缀选取的成分之和 |
| 轮廓测量 | `profiles.py` | 有限窗口测量、歧义标志、实际网格计算量和停止原因 |
| 相对坐标 | `coordinates.py` | 文档中参照约定下的速度 |
| 天空光选择 | `sky_selection.py` | 排除掩码和百分位阈值 |
| 星表几何 | `catalog_geometry.py` | 天体两两角距离 |

构造示例读取`methods_config.json`，建立宽线和窄线成分，并用配置中的随机种子生成含噪像素。可从图中的数值查到轮廓表或像素表，再查看记录有效设置和计算量的`result.json`。下一次比较时改变一个成分、窗口或资源设置，并选择新的输出路径。

指定输出目录后，质量检查命令保存`prepared_pixels.npz`和`quality.json`。`input_valid_mask_all`将每个保留像素对应到原始行。与同一输入中的其他数组比较排除情况时，请保留该选择数组。
