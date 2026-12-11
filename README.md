# PFS quasar spectral analysis

[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

This repository grew from my August–September 2026 summer research at the National Astronomical Observatory of Japan. I studied the peak velocity of broad Mg II emission relative to a narrow [O III] core reference.

The package prepares locally supplied quasar-spectrum arrays, reconstructs selected broad components, measures their peak and widths, compares relative line velocities and inspects sky-pixel selection. The runnable example generates constructed inputs from a JSON configuration.

## Try the methods

Use Python 3.11 or later with [requirements.txt](requirements.txt). The checked environment is Python 3.14.4, NumPy 2.4.4, SciPy 1.17.1 and Matplotlib 3.10.8.

```sh
python -m unittest discover -s tests -v
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example --dry-run
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example
```

The dry run checks the configuration and shows the permitted grid sizes. The calculation writes into a new directory; choose another output path for each comparison.

| File | What to inspect |
| --- | --- |
| `result.json` | Effective configuration and hashes, component membership, peak and width measurements, grid sizes and stopping reason |
| `constructed_profile.csv` | The selected broad profile, added narrow component and their sum |
| `constructed_pixels.csv` | Constructed noisy pixels, sky values and the original-row exclusion mask |
| `methods_example.png` | Profile peaks and sky-threshold exclusions; omit with `--no-plot` |

![Constructed profile and pixel-selection example](artifacts/example_run/methods_example.png)

The left panel shows how an added narrow component moves the combined maximum away from the broad-profile peak. The right panel shows which constructed pixels meet the sky-selection threshold.

## Change a component or calculation budget

Edit [methods_config.json](examples/methods_config.json) to choose the reference wavelength, measurement window, component amplitudes, velocity offsets, log-wavelength widths and random seed. Wavelengths are in Angstrom and velocities in km/s. The command identifies missing or unknown fields and rejects invalid widths before creating output.

Use a point budget to inspect a smaller calculation:

```sh
python -m examples.run_methods --config examples/methods_config.json --output artifacts/small_grid --max-evaluated-points 6002 --no-plot
```

This permits the 2,001-point and 4,001-point grids. The result records 6,002 evaluated points and `converged: false`; the command exits with status 3. At least two consecutive stable comparisons are required for convergence. [Resource controls](docs/resources.md) explain the limits and the unchanged default sequence.

Configuration-file resource settings are overridden by the corresponding command-line options. The result saves the effective settings and their hash alongside the hash of the original configuration file.

## Check your local pixel arrays

Save aligned one-dimensional arrays in an NPZ file with these exact names:

| Array | Unit or type |
| --- | --- |
| `wavelength_nm` | Observed wavelength in nm |
| `flux_njy` | Flux density in nJy; negative finite values are retained |
| `variance_njy2` | Variance in nJy squared |
| `bitmask` | Nonnegative integer mask values |

Choose the rejection flags from your input's mask definitions, then run:

```sh
python -m examples.check_pixels local_pixels.npz --rejected-bits 0x2 --output artifacts/prepared_pixels
```

The command reports retained and rejected counts, overlapping rejection reasons and wavelength order. It preserves row order and saves the original-length selector with the converted arrays. The default input budget is 64 MiB for the file and 64 MiB for its uncompressed members. [Input preparation](docs/input-quality.md) includes a small file-creation example, output units and mask semantics.

## Fit a supplied spectrum

Pass prepared observed-frame wavelength, flux and one-sigma error arrays to `fit_and_measure`. Supply a local PyQSOFit installation, parameter/template files, an initial redshift, a fitting range, a measurement window and the broad-component prefixes to sum. The adapter checks these settings and the pixel structure before constructing the backend. See the [fit configuration example](docs/methods.md#configure-a-fit).

The broad Mg II observable is the peak of the summed selected broad components after continuum/Fe treatment. An individual Gaussian centre and a narrow [O III] core reference have separate meanings. Check component membership, residuals, parameter boundaries and alternative models when interpreting a fit.

## Follow the implementation

| Operation | Source |
| --- | --- |
| Local file checks and pixel selection | [local_input.py](pfs_methods/local_input.py), [spectral_input.py](pfs_methods/spectral_input.py) |
| Configuration validation | [configuration.py](pfs_methods/configuration.py) |
| Backend calls and broad-component reconstruction | [fitting.py](pfs_methods/fitting.py) |
| Peak, widths and adaptive grids | [profiles.py](pfs_methods/profiles.py) |
| Relative line coordinates | [coordinates.py](pfs_methods/coordinates.py) |
| Sky-percentile selection | [sky_selection.py](pfs_methods/sky_selection.py) |
| Pairwise angular separation | [catalog_geometry.py](pfs_methods/catalog_geometry.py) |

The [data flow](docs/architecture.md) connects these modules. [Method notes](docs/methods.md) give the formulas, reference convention and finite-window conditions. The tests cover known Gaussian widths, ambiguous profiles, mask and unit handling, resource limits, configuration errors and backend argument flow using constructed arrays.

## Project background

In the supervised research, I inspected spectra and matched catalogues, then worked on a five-object pilot for the line-profile and velocity comparison. I checked observational errors, data-quality masks and alternative models. In a two-object [O III] sensitivity check, I excluded pixels with strong night-sky emission and repeated the fits to inspect how the blue-side profiles changed.

I worked on the scientific question and literature, interpreted spectrum fields, and designed the analysis workflow and checks with supervisor guidance. I used AI to help write and review the code and documentation. [Contributions and source correspondence](docs/provenance.md) describe the adaptations and upstream software. [Package contents](docs/release-status.md) records the included material and external fitting dependencies.

<a id="japanese"></a>

## 日本語

### PFSクエーサースペクトル解析

このリポジトリは、2026年8〜9月に国立天文台で行ったサマーステューデント研究を基にしています。[O III]狭輝線のコアを基準として、Mg II広輝線ピークの速度を調べました。

本パッケージは、手元のクエーサースペクトル配列を前処理し、指定した広輝線成分の和を再構成します。そのピークと幅を測定し、輝線間の相対速度や夜天光に基づく画素選択を確認できます。実行例はJSON設定から人工データを生成します。

### 方法を試す

Python 3.11以降と[requirements.txt](requirements.txt)の依存パッケージを使います。確認済みの環境はPython 3.14.4、NumPy 2.4.4、SciPy 1.17.1、Matplotlib 3.10.8です。

```sh
python -m unittest discover -s tests -v
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example --dry-run
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example
```

`--dry-run`は設定を検査し、使用できる格子サイズを表示します。計算結果は新しいディレクトリに保存するため、比較ごとに別の出力先を選んでください。

| ファイル | 確認する内容 |
| --- | --- |
| `result.json` | 適用後の設定とハッシュ、選択成分、ピークと幅、格子サイズ、停止理由 |
| `constructed_profile.csv` | 選択した広輝線プロファイル、追加した狭輝線成分、両者の和 |
| `constructed_pixels.csv` | 人工的なノイズ入り画素、夜天光値、元の行に対応する除外マスク |
| `methods_example.png` | プロファイルのピークと夜天光しきい値による除外。`--no-plot`で省略可能 |

![人工プロファイルと画素選択の例](artifacts/example_run/methods_example.png)

左図は狭輝線成分を加えると合成プロファイルの最大位置が広輝線のピークからずれる例です。右図は人工画素のうち夜天光の選択しきい値を満たす画素を示します。

### 成分や計算量の上限を変更する

[methods_config.json](examples/methods_config.json)で基準波長、測定窓、成分の振幅・速度オフセット・対数波長での幅、乱数シードを指定します。波長はAngstrom、速度はkm/sです。コマンドは出力を作成する前に、不足・未知の項目や無効な幅を検出します。

小さい計算で確認するには、評価点数の上限を指定します。

```sh
python -m examples.run_methods --config examples/methods_config.json --output artifacts/small_grid --max-evaluated-points 6002 --no-plot
```

この上限では2,001点と4,001点の格子を評価します。結果は評価点数6,002と`converged: false`を記録し、終了コードは3です。収束には連続した比較で安定条件を2回満たす必要があります。[リソース制御](docs/resources.md)に各上限と既定の格子列を説明しています。

対応するコマンドライン引数は設定ファイルのリソース設定より優先されます。結果には適用後の設定とそのハッシュ、および元の設定ファイルのハッシュを保存します。

### 手元の画素配列を検査する

互いに対応する一次元配列を、以下の正確な名前でNPZファイルに保存します。

| 配列 | 単位・型 |
| --- | --- |
| `wavelength_nm` | 観測系波長、nm |
| `flux_njy` | フラックス密度、nJy。有限な負値は保持 |
| `variance_njy2` | 分散、nJyの二乗 |
| `bitmask` | 非負整数のマスク値 |

入力のマスク定義を調べ、除外するビットを指定して実行します。

```sh
python -m examples.check_pixels local_pixels.npz --rejected-bits 0x2 --output artifacts/prepared_pixels
```

保持・除外した件数、重複する除外理由、波長の順序を報告します。元の行順を保持し、変換後の配列とともに元の長さの選択配列を保存します。既定の入力上限はファイル自体64 MiB、展開後のメンバー合計も64 MiBです。[入力の準備](docs/input-quality.md)に小さなファイルの作成例、出力単位、マスクの意味を説明しています。

### 入力スペクトルをフィットする

準備した観測系の波長・フラックス・1σ誤差を`fit_and_measure`に渡します。ローカルのPyQSOFit、パラメーターとテンプレートのファイル、初期赤方偏移、フィット範囲、測定窓、加算する広輝線成分の接頭辞が必要です。アダプターはバックエンドを構築する前に、設定と画素構造を検査します。[フィット設定例](docs/methods.md#configure-a-fit)を参照してください。

Mg II広輝線の測定量は、連続光とFeの処理後に、選択した広輝線成分を足したプロファイルのピークです。個々のガウス成分の中心、[O III]狭輝線コアの基準速度とは意味が異なります。フィットの解釈では、選択した成分、残差、パラメーター境界、代替モデルを確認してください。

### 実装を読む

| 操作 | ソース |
| --- | --- |
| ローカルファイルの検査と画素選択 | [local_input.py](pfs_methods/local_input.py)、[spectral_input.py](pfs_methods/spectral_input.py) |
| 設定の検証 | [configuration.py](pfs_methods/configuration.py) |
| バックエンド呼出しと広輝線成分の再構成 | [fitting.py](pfs_methods/fitting.py) |
| ピーク、幅、適応格子 | [profiles.py](pfs_methods/profiles.py) |
| 輝線間の相対座標 | [coordinates.py](pfs_methods/coordinates.py) |
| 夜天光の百分位による選択 | [sky_selection.py](pfs_methods/sky_selection.py) |
| 天体間の離角 | [catalog_geometry.py](pfs_methods/catalog_geometry.py) |

[データの流れ](docs/architecture.md)で各モジュールを結び、[方法](docs/methods.md)で式、基準の規約、有限測定窓の条件を説明しています。テストでは人工配列を用い、既知のガウス幅、曖昧なプロファイル、マスクと単位、リソース上限、設定エラー、バックエンドへの引数を確認します。

### 研究の背景

指導を受けながらスペクトルを調べ、カタログを照合し、5天体で輝線プロファイルと速度を比較しました。観測誤差、データ品質マスク、代替モデルを確認しました。[O III]の2天体の感度検討では、夜天光が強い画素を除いて再フィットし、青側の形状がどう変わるかを調べました。

研究課題と文献、スペクトルの各フィールドを検討し、指導教員の助言を受けて解析手順と確認方法を設計しました。コードの作成・確認と文書の準備にはAIを活用しました。[貢献と原ソースとの対応](docs/provenance.md)に変更内容と上流ソフトウェア、[収録内容](docs/release-status.md)に含むものと外部フィット依存を示しています。

<a id="chinese"></a>

## 中文

### PFS类星体光谱分析

本仓库源于我2026年8月至9月在日本国立天文台参加的暑期研究。我以[O III]窄发射线核心为参照，研究Mg II宽发射线峰的速度。

程序准备本地提供的类星体光谱数组，重建所选宽线成分之和，测量峰位和宽度，比较谱线间相对速度，并检查按天空背景光选取像素的方法。可运行示例根据JSON配置生成构造输入。

### 运行方法示例

使用Python 3.11或以上版本，安装[requirements.txt](requirements.txt)中的依赖。已检查环境为Python 3.14.4、NumPy 2.4.4、SciPy 1.17.1、Matplotlib 3.10.8。

```sh
python -m unittest discover -s tests -v
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example --dry-run
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example
```

预检查验证配置并显示允许的网格大小。计算写入新目录，每次比较应选择不同输出路径。

| 文件 | 查看内容 |
| --- | --- |
| `result.json` | 实际生效配置及哈希、成分选择、峰位与宽度、网格大小、停止原因 |
| `constructed_profile.csv` | 所选宽线轮廓、附加窄线成分及两者之和 |
| `constructed_pixels.csv` | 构造的含噪像素、天空背景值、对应原始行的排除掩码 |
| `methods_example.png` | 轮廓峰值及天空光阈值排除；使用`--no-plot`可省略 |

![构造轮廓与像素选择示例](artifacts/example_run/methods_example.png)

左图展示附加窄线成分如何使合成轮廓的最大值偏离宽线峰；右图展示哪些构造像素满足天空光选择阈值。

### 修改成分或计算预算

编辑[methods_config.json](examples/methods_config.json)，选择参考波长、测量窗口、成分振幅、速度偏移、对数波长宽度和随机种子。波长单位为埃，速度为km/s。程序在创建输出前报告缺失或未知字段，并拒绝无效宽度。

可限制评价点数，先查看较小计算：

```sh
python -m examples.run_methods --config examples/methods_config.json --output artifacts/small_grid --max-evaluated-points 6002 --no-plot
```

此设置允许2,001点和4,001点网格，共评价6,002点，结果记录`converged: false`，程序以状态码3退出。收敛需要连续两次比较达到稳定条件。[资源控制](docs/resources.md)说明各上限和保留的默认网格序列。

对应命令行选项优先于配置文件的资源设置。输出同时保存实际生效配置及其哈希，以及原配置文件的哈希。

### 检查本地像素数组

把逐行对齐的一维数组按下列准确名称保存为NPZ文件：

| 数组 | 单位或类型 |
| --- | --- |
| `wavelength_nm` | 观测系波长，nm |
| `flux_njy` | 流量密度，nJy；保留有限负值 |
| `variance_njy2` | 方差，nJy平方 |
| `bitmask` | 非负整数掩码值 |

根据输入数据的掩码定义选择需要排除的标志，再运行：

```sh
python -m examples.check_pixels local_pixels.npz --rejected-bits 0x2 --output artifacts/prepared_pixels
```

命令报告保留和排除数量、可重叠的排除原因以及波长顺序。它保持原始行序，并在转换后的数组旁保存与原始输入等长的选择数组。默认文件大小上限为64 MiB，解压后各成员之和的上限也为64 MiB。[输入准备](docs/input-quality.md)包含小文件创建示例、输出单位和掩码含义。

### 拟合输入光谱

向`fit_and_measure`提供预处理后的观测系波长、流量和一倍标准差误差数组。还需本地PyQSOFit、参数与模板文件、初始红移、拟合范围、测量窗口，以及要相加的宽线成分前缀。适配器在构建后端前检查这些设置和像素结构。见[拟合配置示例](docs/methods.md#configure-a-fit)。

Mg II宽线测量的是连续谱和Fe处理后，所选宽线成分总轮廓的峰位。单个高斯中心和[O III]窄线核心参照分别有不同含义。解释拟合时，应检查成分归属、残差、参数边界和替代模型。

### 阅读实现

| 操作 | 源码 |
| --- | --- |
| 本地文件检查与像素选择 | [local_input.py](pfs_methods/local_input.py)、[spectral_input.py](pfs_methods/spectral_input.py) |
| 配置验证 | [configuration.py](pfs_methods/configuration.py) |
| 后端调用与宽线成分重建 | [fitting.py](pfs_methods/fitting.py) |
| 峰位、宽度与自适应网格 | [profiles.py](pfs_methods/profiles.py) |
| 谱线相对坐标 | [coordinates.py](pfs_methods/coordinates.py) |
| 天空光百分位选择 | [sky_selection.py](pfs_methods/sky_selection.py) |
| 天体两两角距离 | [catalog_geometry.py](pfs_methods/catalog_geometry.py) |

[数据流程](docs/architecture.md)串联各模块。[方法说明](docs/methods.md)给出公式、参照约定和有限窗口条件。测试使用构造数组，覆盖已知高斯宽度、存在歧义的轮廓、掩码和单位、资源限制、配置错误，以及传给后端的参数。

### 项目背景

在有导师指导的研究中，我检查光谱并匹配星表，开展五个天体的谱线轮廓与速度比较，检查观测误差、数据质量掩码和替代模型。针对两个天体的[O III]敏感性检查，我排除天空背景光较强的像素后重新拟合，查看蓝侧轮廓如何变化。

我参与研究问题与文献梳理，解释光谱字段，并在导师建议下设计分析步骤和检查方法。AI协助编写、检查代码和准备文档。[贡献与来源对应](docs/provenance.md)说明适配内容及上游软件；[包的内容](docs/release-status.md)说明收录材料和外部拟合依赖。
