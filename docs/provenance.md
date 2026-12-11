# Contributions and source correspondence

[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

With supervisor guidance during August–September 2026, I worked on the scientific question, read the literature and interpreted the spectrum fields. I designed the analysis workflow, chose the checks and reviewed the results. AI helped me write and check code and prepare documentation. This package organises selected methods, explicit local-array interfaces and constructed-input tests.

| Project method | Included implementation |
| --- | --- |
| Emission-profile measurement | `profiles.py` retains the profile definitions and adaptive-grid stability rule |
| Pixel preparation and fitting | `spectral_input.py` and `fitting.py` adapt the methods to supplied arrays and explicit settings |
| Relative line coordinates | `coordinates.py` retains the wavelength and velocity formulas |
| Sky-pixel selection | `sky_selection.py` retains the percentile rule, including threshold ties |
| Catalogue geometry | `catalog_geometry.py` retains pairwise spherical separation |

The selected mathematical definitions were compared with the project records during preparation. This edition adds field-specific input checks, local NPZ inspection, effective-configuration records and limits on adaptive-grid work. The examples generate their inputs mathematically.

The fitting backend is the separately installed [PyQSOFit](https://github.com/legolason/PyQSOFit) package. Its code, templates, authorship and GPL-3.0 licence remain upstream. PFS reduction software is also maintained by its upstream authors. Neither system is redistributed in this package.

<a id="japanese"></a>

## 日本語

### 貢献と原ソースとの対応

2026年8〜9月に指導を受けながら研究課題を検討し、文献を読み、スペクトルの各フィールドを解釈しました。解析手順を設計し、確認方法を選び、結果を検討しました。AIはコードの作成・確認と文書の準備に活用しました。本パッケージは、研究で用いた一部の方法を整理し、ローカル配列を明示的に渡すインターフェースと人工入力のテストを収録しています。

| 研究での方法 | 収録した実装 |
| --- | --- |
| 輝線プロファイルの測定 | `profiles.py`はプロファイルの定義と適応格子の安定条件を保持 |
| 画素の準備とフィット | `spectral_input.py`と`fitting.py`は入力配列と明示した設定を扱うよう適応 |
| 輝線間の相対座標 | `coordinates.py`は波長と速度の式を保持 |
| 夜天光に基づく画素選択 | `sky_selection.py`はしきい値と等しい値も含む百分位の規則を保持 |
| カタログの幾何計算 | `catalog_geometry.py`は天体間の球面離角を保持 |

収録する数学的定義を、準備時に研究記録と比較しました。この版では項目別の入力検査、ローカルNPZの確認、適用後の設定の記録、適応格子の計算量制限を加えています。実行例の入力は数式から生成します。

フィットのバックエンドは別途導入する[PyQSOFit](https://github.com/legolason/PyQSOFit)です。そのコード、テンプレート、著作者、GPL-3.0ライセンスは上流プロジェクトに属します。PFSデータ処理ソフトウェアも上流の著作者が保守しています。いずれも本パッケージには再配布していません。

<a id="chinese"></a>

## 中文

### 贡献与来源对应

2026年8月至9月，在导师指导下，我参与研究问题、阅读文献并解释光谱字段。我设计分析步骤、选择检查方法并审看结果。AI协助编写与检查代码、准备文档。本包整理其中选定的方法、明确接受本地数组的接口，以及构造输入测试。

| 项目方法 | 收录实现 |
| --- | --- |
| 发射线轮廓测量 | `profiles.py`保留轮廓定义和自适应网格稳定规则 |
| 像素准备与拟合 | `spectral_input.py`和`fitting.py`将方法适配为接收提供的数组与明确设置 |
| 谱线相对坐标 | `coordinates.py`保留波长与速度公式 |
| 天空光像素选择 | `sky_selection.py`保留百分位规则，包括与阈值相等的情况 |
| 星表几何 | `catalog_geometry.py`保留两两球面角距离 |

整理时，已将选定的数学定义与项目记录比较。本版增加逐字段输入检查、本地NPZ检查、有效配置记录，以及自适应网格计算量限制。示例以数学方式生成输入。

拟合后端是单独安装的[PyQSOFit](https://github.com/legolason/PyQSOFit)。其代码、模板、作者及GPL-3.0许可归上游项目。PFS数据处理软件也由上游作者维护。本包不再分发这两套系统。
