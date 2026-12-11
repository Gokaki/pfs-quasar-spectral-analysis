# Check local spectral pixels

[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

Call `prepare_pixels` with aligned wavelength, flux density, variance and
integer mask arrays. It returns the selected pixels, a selector for the original
rows and a summary of the exclusions.

```python
import numpy as np
from pfs_methods.spectral_input import prepare_pixels

pixels = prepare_pixels(
    wavelength_nm=[500, 501, 502, 503],
    flux_njy=[10, np.nan, -4, 2],
    variance_njy2=[4, 4, 9, 0],
    bitmask=np.array([0, 0, 4, 0], dtype=np.uint32),
    rejected_bits=2,
)
print(np.flatnonzero(pixels["input_valid_mask_all"]).tolist())
print(pixels["wavelength_obs_A"].tolist())
print(pixels["input_quality"]["rejection_counts"])
```

The selected row indices are `[0, 2]`, with observed wavelengths
`[5000.0, 5020.0]` Angstrom. The NaN flux and zero variance exclude the other
rows. Negative finite flux remains eligible. The mask value 4 remains eligible
because this example rejects bit 2; choose the rejection bits from your own
input's mask definitions.

## Check an NPZ file

Save local arrays under the exact argument names. This constructed example
creates `local_pixels.npz`; choose another filename if it already exists.

```python
from pathlib import Path
import numpy as np

with Path("local_pixels.npz").open("xb") as stream:
    np.savez(
        stream,
        wavelength_nm=np.array([500, 501, 502, 503, 504.]),
        flux_njy=np.array([10, np.nan, -4, 2, 8.]),
        variance_njy2=np.array([4, 4, 9, 0, 1.]),
        bitmask=np.array([0, 0, 4, 0, 0], dtype=np.uint32),
    )
```

From the repository directory, run:

```sh
python -m examples.check_pixels local_pixels.npz --rejected-bits 0x2 --output artifacts/prepared_pixels
```

The command retains original rows `[0, 2, 4]` and reports observed wavelengths
from 5000 to 5040 Angstrom. The new output directory contains
`prepared_pixels.npz` with converted arrays and the original-length selector,
and `quality.json` with the counts, units and fit-structure status. Choose a new
output directory for each run.

The loader accepts exactly these four plain numeric arrays in NPY version 1
or 2 members and loads them with `allow_pickle=False`. Its default limit is
64 MiB for the NPZ file and, separately, 64 MiB for the sum of uncompressed NPY
members including headers. It checks the stored and declared sizes before
loading the arrays. Use `--max-input-bytes` to set both limits for a larger file.

An empty or non-increasing selection still produces the diagnostic output;
the command exits with status 3 and gives a next action. Status 0 means that
at least three retained pixels are in increasing order. Input errors exit with
status 2; file-access or missing-dependency errors exit with status 1.

## Supply the stated units

| Argument | Expected values |
| --- | --- |
| `wavelength_nm` | Observed-frame wavelength in nm |
| `flux_njy` | F_nu flux density in nJy |
| `variance_njy2` | Variance in nJy squared |
| `bitmask` | Nonnegative integer mask values, one per pixel |
| `rejected_bits` | Nonnegative integer selecting the bits that exclude a row |

The pixel arrays must be one-dimensional and have equal shapes. Supply real
integer or floating-point measurement arrays and use `np.nan` for missing
measurements. Boolean, complex, date, timedelta, string and object measurement
arrays raise a field-specific error. An empty mask list is accepted when the
pixel arrays are empty.

For a unit-bearing object, first convert to the stated unit, then pass its
numeric values. With Astropy Quantity, for example, use
`wavelength.to_value("nm")`. Match the wavelength convention to your reference
lines: a vacuum-wavelength recipe requires vacuum input wavelengths.

The conversion uses `wavelength_A = wavelength_nm * 10` and
`F_lambda = F_nu * 1e-32 * 2.99792458e18 / wavelength_A**2`.
This wavelength dependence follows the
[spectral-density conversion](https://docs.astropy.org/en/stable/units/equivalencies.html#spectral-flux-and-luminosity-density-units).
After conversion, the helper divides flux and one-sigma error values by `1e-17`.
The returned arrays therefore use `1e-17 erg s^-1 cm^-2 Angstrom^-1` as their
unit. The error conversion starts with
`sqrt(variance_njy2)`. Supply variance rather than standard deviation or inverse
variance.

## Read the selected rows and diagnostics

A row is retained when wavelength is finite and positive, flux is finite,
variance is finite and positive, and `(bitmask & rejected_bits) == 0`.
`input_valid_mask_all` has the original input length; `True` retains a row.
All selected output arrays keep those rows in their original order.

| Returned field | Meaning |
| --- | --- |
| `wavelength_obs_A` | Selected observed-frame wavelengths in Angstrom |
| `flux_obs_scaled` | Selected F_lambda values in units of 1e-17 erg s^-1 cm^-2 Angstrom^-1 |
| `sigma_obs_scaled` | Selected one-sigma errors with the same scaling |
| `input_valid_mask_all` | Original-length Boolean selector; True retains a row |
| `input_quality` | Counts and order information listed below |

`input_quality` contains `input_count`, `retained_count`, `rejected_count`,
`has_retained_pixels`, `rejection_counts` and `retained_wavelength_order`.
The reason counts cover nonfinite wavelength, nonpositive finite wavelength,
nonfinite flux, nonfinite variance, nonpositive finite variance and rejected
mask bits. A row with both NaN flux and zero variance contributes to both reason
counts; `rejected_count` counts that row once.

Empty inputs and selections with no retained rows return empty numeric arrays
and `has_retained_pixels=false`. Inspect the reason counts and your rejection-bit
selection before fitting. The fitting adapter requires at least three retained
pixels in strictly increasing observed wavelength.

`retained_wavelength_order` is `empty`, `single`, `increasing`, `decreasing` or
`nonmonotonic`. Increasing and decreasing are strict; repeated wavelengths in
an array with at least two rows count as nonmonotonic. For a decreasing or
nonmonotonic selection, check the original row order and duplicate wavelengths
before fitting.

## Correct an input error

| Reported problem | Next action |
| --- | --- |
| A field has the wrong shape | Keep one value per pixel and align all arrays to the same original rows. |
| A measurement has an unsupported dtype | Create a real integer or floating-point array explicitly; use np.nan for missing measurements. |
| An array carries units | Convert to the argument's stated unit before passing numeric values. |
| An array contains active masked values | Encode those exclusions in the supplied bitmask, or use np.nan in the affected measurement array. Keep the pixel arrays aligned. |
| The bitmask is floating-point, Boolean or contains negative values | Check the dataset's mask definitions and supply nonnegative integer mask values. |
| Unit conversion exceeds floating-point limits or produces nonfinite values or nonpositive errors | Check the input units and numeric magnitudes before retrying. |

NumPy masked arrays use `True` to exclude values, as described in the
[NumPy masked-array guide](https://numpy.org/doc/stable/reference/maskedarray.generic.html).
Resolve active NumPy masks before calling this helper. Its returned
`input_valid_mask_all` uses `True` for retained rows.


<a id="japanese"></a>

## 日本語

### ローカルのスペクトル画素を検査する

`prepare_pixels`に、対応する波長、フラックス密度、分散、整数マスク配列を渡します。選択した画素、元の行の選択配列、除外の集計を返します。

```python
import numpy as np
from pfs_methods.spectral_input import prepare_pixels

pixels = prepare_pixels(
    wavelength_nm=[500, 501, 502, 503],
    flux_njy=[10, np.nan, -4, 2],
    variance_njy2=[4, 4, 9, 0],
    bitmask=np.array([0, 0, 4, 0], dtype=np.uint32),
    rejected_bits=2,
)
print(np.flatnonzero(pixels["input_valid_mask_all"]).tolist())
print(pixels["wavelength_obs_A"].tolist())
print(pixels["input_quality"]["rejection_counts"])
```

選択する元の行は`[0, 2]`、観測系波長は`[5000.0, 5020.0]` Angstromです。残りはフラックスのNaNとゼロ分散で除外します。有限な負のフラックスは保持します。この例は値2のビットを除外対象にするため、マスク値4の画素は保持します。入力データのマスク定義に従って除外ビットを選んでください。

### NPZファイルを検査する

引数と同じ正確な名前で配列を保存します。次の人工入力例は`local_pixels.npz`を作ります。同名ファイルがあれば別名を指定してください。

```python
from pathlib import Path
import numpy as np

with Path("local_pixels.npz").open("xb") as stream:
    np.savez(
        stream,
        wavelength_nm=np.array([500, 501, 502, 503, 504.]),
        flux_njy=np.array([10, np.nan, -4, 2, 8.]),
        variance_njy2=np.array([4, 4, 9, 0, 1.]),
        bitmask=np.array([0, 0, 4, 0, 0], dtype=np.uint32),
    )
```

リポジトリのディレクトリから実行します。

```sh
python -m examples.check_pixels local_pixels.npz --rejected-bits 0x2 --output artifacts/prepared_pixels
```

元の行`[0, 2, 4]`を保持し、観測系波長は5000〜5040 Angstromと報告します。新しい出力先の`prepared_pixels.npz`には単位変換した配列と元の長さの選択配列、`quality.json`には件数、単位、フィットに必要な構造の状態を保存します。実行ごとに新しい出力先を選んでください。

ローダーは上記の4つの通常の数値配列のみを受け付け、NPYバージョン1または2のメンバーを`allow_pickle=False`で読みます。既定上限はNPZファイル64 MiB、およびヘッダーを含む展開後の全NPYメンバー合計64 MiBです。配列の読込み前に、保存されたサイズと宣言されたサイズを確認します。大きいファイルでは`--max-input-bytes`で両方の上限を設定します。

選択結果が空、または波長が厳密な増加順でなくても診断出力を保存し、終了コード3と次の操作を返します。0は3画素以上が残り、増加順であることを示します。入力エラーは2、ファイルアクセスや依存パッケージの不足は1です。

### 指定した単位を使う

| 引数 | 必要な値 |
| --- | --- |
| `wavelength_nm` | 観測系波長、nm |
| `flux_njy` | F_nuフラックス密度、nJy |
| `variance_njy2` | 分散、nJyの二乗 |
| `bitmask` | 画素ごとの非負整数マスク |
| `rejected_bits` | 行を除外するビットを指定する非負整数 |

各画素配列は一次元で、形状をそろえます。測定値には整数型または実数の浮動小数点型を用い、欠測は`np.nan`で表します。真偽値、複素数、日付、時間差、文字列、object型の測定配列は、その項目を示すエラーになります。画素配列が空の場合は空のマスクリストを使えます。

単位を持つオブジェクトは、まず指定単位へ変換してから数値を渡します。例えばAstropy Quantityでは`wavelength.to_value("nm")`を使います。基準輝線と波長規約を合わせてください。真空波長の設定には真空波長の入力が必要です。

変換式は`wavelength_A = wavelength_nm * 10`、`F_lambda = F_nu * 1e-32 * 2.99792458e18 / wavelength_A**2`です。波長依存性は[スペクトル密度の変換](https://docs.astropy.org/en/stable/units/equivalencies.html#spectral-flux-and-luminosity-density-units)に従います。変換後、フラックスと1σ誤差を`1e-17`で割るため、返す配列の単位は`1e-17 erg s^-1 cm^-2 Angstrom^-1`です。誤差は`sqrt(variance_njy2)`から変換します。標準偏差や逆分散ではなく分散を渡してください。

### 選択行と診断を読む

波長が有限で正、フラックスが有限、分散が有限で正、かつ`(bitmask & rejected_bits) == 0`の行を保持します。`input_valid_mask_all`は元の入力と同じ長さで、`True`が保持を表します。選択後の出力配列は元の行順です。

| 返す項目 | 意味 |
| --- | --- |
| `wavelength_obs_A` | 選択した観測系波長、Angstrom |
| `flux_obs_scaled` | 選択したF_lambda、単位1e-17 erg s^-1 cm^-2 Angstrom^-1 |
| `sigma_obs_scaled` | 同じスケールの1σ誤差 |
| `input_valid_mask_all` | 元の長さの真偽値選択配列。Trueが保持 |
| `input_quality` | 下記の件数と順序情報 |

`input_quality`には`input_count`、`retained_count`、`rejected_count`、`has_retained_pixels`、`rejection_counts`、`retained_wavelength_order`が入ります。理由別の件数は、非有限波長、正でない有限波長、非有限フラックス、非有限分散、正でない有限分散、除外ビットです。フラックスがNaNかつ分散ゼロの行は両方の理由に数えますが、`rejected_count`では一度だけ数えます。

入力や選択結果が空なら空の数値配列と`has_retained_pixels=false`を返します。フィット前に理由別の件数と除外ビットを確認してください。フィットアダプターは厳密な波長増加順で3画素以上を必要とします。

`retained_wavelength_order`は`empty`、`single`、`increasing`、`decreasing`、`nonmonotonic`のいずれかです。増加・減少は厳密で、2行以上の配列に波長の重複があれば`nonmonotonic`です。減少順や非単調の場合は、フィット前に元の行順と重複波長を確認します。

### 入力エラーを直す

| 問題 | 次の操作 |
| --- | --- |
| 形状が合わない | 各画素に1つずつ値を持たせ、全配列を同じ元の行に対応させる |
| 測定配列が未対応の型 | 整数型または実数の浮動小数点型の配列を明示的に作り、欠測はnp.nanにする |
| 配列に単位が付いている | 指定単位へ変換してから数値を渡す |
| NumPyマスクでTrueになっている除外項目がある | 除外を入力bitmaskに記録するか該当測定値をnp.nanにし、配列の対応を保つ |
| bitmaskが浮動小数点・真偽値・負値を含む | データのマスク定義を確認し、非負整数を渡す |
| 単位変換で浮動小数点の上限を超える、非有限値や正でない誤差になる | 入力単位と数値の桁を確認してから再実行する |

[NumPyマスク配列の説明](https://numpy.org/doc/stable/reference/maskedarray.generic.html)のとおり、NumPyのマスクでは`True`が除外です。この補助関数を呼ぶ前に、NumPyマスクでTrueになっている除外項目を処理してください。返される`input_valid_mask_all`では`True`が保持を表します。

<a id="chinese"></a>

## 中文

### 检查本地光谱像素

向`prepare_pixels`传入对齐的波长、流量密度、方差和整数掩码数组。它返回所选像素、原始行的选择数组和排除情况汇总。

```python
import numpy as np
from pfs_methods.spectral_input import prepare_pixels

pixels = prepare_pixels(
    wavelength_nm=[500, 501, 502, 503],
    flux_njy=[10, np.nan, -4, 2],
    variance_njy2=[4, 4, 9, 0],
    bitmask=np.array([0, 0, 4, 0], dtype=np.uint32),
    rejected_bits=2,
)
print(np.flatnonzero(pixels["input_valid_mask_all"]).tolist())
print(pixels["wavelength_obs_A"].tolist())
print(pixels["input_quality"]["rejection_counts"])
```

保留的原始行索引为`[0, 2]`，观测系波长为`[5000.0, 5020.0]`埃。其他行因流量为NaN或方差为零而排除。有限的负流量保留。示例只排除值为2的位，因此掩码值4的行仍可保留；请根据自身输入的掩码定义选择排除位。

### 检查NPZ文件

按参数的准确名称保存本地数组。下面的构造示例创建`local_pixels.npz`；同名文件已存在时应另取文件名。

```python
from pathlib import Path
import numpy as np

with Path("local_pixels.npz").open("xb") as stream:
    np.savez(
        stream,
        wavelength_nm=np.array([500, 501, 502, 503, 504.]),
        flux_njy=np.array([10, np.nan, -4, 2, 8.]),
        variance_njy2=np.array([4, 4, 9, 0, 1.]),
        bitmask=np.array([0, 0, 4, 0, 0], dtype=np.uint32),
    )
```

从仓库目录运行：

```sh
python -m examples.check_pixels local_pixels.npz --rejected-bits 0x2 --output artifacts/prepared_pixels
```

命令保留原始行`[0, 2, 4]`，报告观测系波长5000至5040埃。新输出目录包含`prepared_pixels.npz`中的转换数组及原长选择数组，以及`quality.json`中的计数、单位和拟合结构状态。每次运行选择新输出目录。

加载器仅接受上述四个普通数值数组，成员须为NPY版本1或2，使用`allow_pickle=False`加载。默认分别限制NPZ文件为64 MiB、含头部的解压后NPY成员总和为64 MiB。它在加载数组前检查存储大小和声明大小。较大文件可用`--max-input-bytes`同时设置两个上限。

空选择或波长不严格递增时仍生成诊断输出，以状态3退出并提示下一步。状态0表示至少保留三个严格递增的像素。输入错误为状态2，文件访问或缺依赖为状态1。

### 提供规定单位

| 参数 | 预期值 |
| --- | --- |
| `wavelength_nm` | 观测系波长，nm |
| `flux_njy` | F_nu流量密度，nJy |
| `variance_njy2` | 方差，nJy平方 |
| `bitmask` | 每像素一个非负整数掩码值 |
| `rejected_bits` | 指定排除位的非负整数 |

像素数组须为一维且形状相同。测量数组使用整数或浮点类型的实数，缺失测量用`np.nan`。布尔、复数、日期、时间差、字符串和对象类型的测量数组会引发指明字段的错误。像素数组为空时，可接受空掩码列表。

带单位对象须先转成规定单位，再传数值。例如Astropy Quantity用`wavelength.to_value("nm")`。波长约定须与参考线一致：真空波长配置要求输入真空波长。

转换使用`wavelength_A = wavelength_nm * 10`与`F_lambda = F_nu * 1e-32 * 2.99792458e18 / wavelength_A**2`。该波长依赖来自[光谱密度转换](https://docs.astropy.org/en/stable/units/equivalencies.html#spectral-flux-and-luminosity-density-units)。转换后，流量和一倍标准差误差除以`1e-17`，所以返回数组的单位为`1e-17 erg s^-1 cm^-2 Angstrom^-1`。误差转换从`sqrt(variance_njy2)`开始；应提供方差，而不是标准差或逆方差。

### 阅读所选行与诊断

波长有限且为正、流量有限、方差有限且为正，并且`(bitmask & rejected_bits) == 0`时，保留该行。`input_valid_mask_all`与原始输入等长，`True`表示保留。所选输出数组保持原始行序。

| 返回字段 | 含义 |
| --- | --- |
| `wavelength_obs_A` | 所选观测系波长，埃 |
| `flux_obs_scaled` | 所选F_lambda，单位1e-17 erg s^-1 cm^-2 Angstrom^-1 |
| `sigma_obs_scaled` | 同等缩放的一倍标准差误差 |
| `input_valid_mask_all` | 原长布尔选择数组，True表示保留 |
| `input_quality` | 下文中的计数和顺序信息 |

`input_quality`包含`input_count`、`retained_count`、`rejected_count`、`has_retained_pixels`、`rejection_counts`和`retained_wavelength_order`。原因计数覆盖非有限波长、非正的有限波长、非有限流量、非有限方差、非正的有限方差，以及被排除掩码位。同一行若流量为NaN且方差为零，会计入两类原因，而`rejected_count`只计该行一次。

空输入或没有保留行时，返回空数值数组和`has_retained_pixels=false`。拟合前先检查原因计数及排除位选择。拟合适配器要求至少三个按观测波长严格递增排列的保留像素。

`retained_wavelength_order`可为`empty`、`single`、`increasing`、`decreasing`或`nonmonotonic`。递增和递减均为严格顺序；至少两行时存在重复波长即视为非单调。递减或非单调选择在拟合前须检查原始行序和重复波长。

### 修正输入错误

| 报告的问题 | 下一步 |
| --- | --- |
| 字段形状不正确 | 每个像素保留一个值，并将全部数组对应同一组原始行 |
| 测量类型不受支持 | 明确创建整数或浮点类型的实数数组，缺失值用np.nan |
| 数组带单位 | 先转成参数规定单位，再传入数值 |
| 数组包含实际被掩蔽的值 | 将排除信息编码进bitmask，或将受影响测量设为np.nan，保持数组对齐 |
| bitmask是浮点数、布尔值或包含负值 | 核对数据掩码定义，提供非负整数 |
| 单位转换超出浮点范围，或产生非有限值、非正误差 | 重试前检查输入单位和数值量级 |

[NumPy掩码数组说明](https://numpy.org/doc/stable/reference/maskedarray.generic.html)中的`True`表示排除。调用本函数前应处理NumPy掩码中实际标为True的排除项；函数返回的`input_valid_mask_all`中`True`则表示保留。
