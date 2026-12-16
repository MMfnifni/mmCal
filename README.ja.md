# mmCalculator – Mathematical Machinery Calculator

© 2021–2026 mmKreutzef (aka Daiki.NIIMI)  
Licensed under the BSD 3-Clause License

**最新リリース: v1.6.1**

[English](README.md) | [日本語](README.ja.md)

mmCal は，整数・分数・根号や記号式を扱うコマンドライン電卓である。厳密な値を保ったまま式を組み合わせ，必要なところで `N[式,桁数]` を使って近似値を求められる。

## 細かいことは置いておいて使用例 - 六つの数学の小問

各例は `In` の `>` より右の式を上から順に入力する。角度は既定のラジアンである。`mmCal --layout single` で起動すると，配列も以下と同じく1行で表示される。詳しい記法は[早見表](docs/CHEATSHEET.ja.md)と[リファレンス](docs/reference.ja.md)を参照。

### 例1 - 18桁では整数，36桁では？

$e^{\pi\sqrt{163}}$ を，有効数字18桁と36桁で比べる。

```text
In [1]> N[exp[Pi*sqrt[163]],18]
Out[1]> 262537412640768744.0

In [2]> N[exp[Pi*sqrt[163]],36]
Out[2]> 262537412640768743.999999999999250073
```

次の整数まで，あと約 $7.5\times10^{-13}$ である。最初の近似値にはこの差が見えない。そこで2回目も元の式から計算する。

### 例2 - 2と4を見つけたら，もう一つ

$2^x=x^2$ に $2$ と $4$ を代入すれば，どちらも両辺が一致する。実数解はこれで全部だろうか。

```text
In [3]> N[at[solve[2^x==x^2,x,Real],x],10]
Out[3]> {-0.7666646960, 2.0, 4.0}
```

負の側では $2^x$ は増加し，$x^2$ は減少する。$x=-1$ と $x=0$ で大小が逆転するので，この間でちょうど一度交わる。

### 例3 - 目を彫り替えたサイコロを，和だけで見抜けるか

公平な六面サイコロを独立に二つ振る。一方の目を `1,2,2,3,3,4`，もう一方を `1,3,4,5,6,8` に彫り替えた。普通のサイコロ二つと，出目の和の分布はどう変わるだろうか。

```text
In [4]> convolve[{1,1,1,1,1,1},{1,1,1,1,1,1}]
Out[4]> {1, 2, 3, 4, 5, 6, 5, 4, 3, 2, 1}

In [5]> convolve[{1,2,2,1},{1,0,1,1,1,1,0,1}]==%
Out[5]> True
```

各配列には，1の目から順に面の数を入れる。例えば `{1,2,2,1}` は，1と4が各1面，2と3が各2面である。畳み込み `convolve` は，和が2から12になる場合の数を順に返す。`%` で直前の結果と比べると，どの和も場合の数が一致する。

### 例4 - 分子と分母が，もう一度現れる

$\sqrt{2}$ の12桁の近似値から分数 $p/q$ を求め，分子と分母をペル方程式 $p^2-2q^2=1$ に入れてみる。

```text
In [6]> rationalize[N[sqrt[2],12]]
Out[6]> 665857/470832

In [7]> 665857^2-2*470832^2
Out[7]> 1

In [8]> expand[(3+2sqrt[2])^8]
Out[8]> 665857+470832sqrt[2]
```

同じ二つの整数が，今度は展開式の係数として現れる。$3+2\sqrt{2}$ と $3-2\sqrt{2}$ の積は1であり，それぞれを8乗しても積は1のままである。

### 例5 - フィボナッチ数を留数で取り出す

$F_0=0$，$F_1=1$ とする。母函数 $1/(1-x-x^2)=1+x+2x^2+3x^3+5x^4+\cdots$ の係数を順に読むと，フィボナッチ数が並ぶ。$x^{20}$ の係数は $F_{21}$ である。

```text
In [9]> seriesCoefficient[1/(1-x-x^2),{x,0,20}]
Out[9]> 10946

In [10]> residue[1/(z^21*(1-z-z^2)),{z,0}]
Out[10]> 10946
```

$z^{21}$ で割ると，$z^{20}$ の項は $z^{-1}$ の項に移る。その係数が原点での留数である。

### 例6 - 四分円と，円の見えない二つの式

半径1の四分円の面積，有限和の極限，そして正の実数 $n$ を含む積分を比べる。

```text
In [11]> integrate[sqrt[1-x^2],{x,0,1}]
Out[11]> Pi/4

In [12]> limit[sum[n/(n^2+k^2),{k,1,n}],n,Infinity]
Out[12]> Pi/4

In [13]> integrate[sin[x]^n/(sin[x]^n+cos[x]^n),{x,0,Pi/2},n>0]
Out[13]> Pi/4
```

和の各項は $\frac{1}{n}\frac{1}{1+(k/n)^2}$ と書ける。これは $1/(1+x^2)$ を区間 $[0,1]$ で積分するための区分求積であり，極限は $\arctan 1-\arctan 0$ である。

最後の積分では $x$ を $\pi/2-x$ に置き換えると正弦と余弦が入れ替わる。元の被積分函数と足せば1になるので，答えはいつでも積分区間の長さの半分である。

## v1.6.1

`at[解集合,変数]` で指定した変数の解をまとめて取り出せる。陰函数・逆函数・媒介変数表示の微分，曲線間の面積や弧長の計算，閉区間での不等式の証明を追加した。対話画面は複数行入力に対応し，図を PNG・WebP でも保存できる。単位の書き方と `factorint` の返値など，互換性に関わる変更は[変更履歴](CHANGELOG.ja.md)を参照。

## v1.6.0

v1.6.0は，**描画・Export基盤を正式機能として追加し，exact symbolic coreを一般算法へ拡張した版**である。v1.5.xで固めたcertified numerical evaluationとbranch/domain安全性を維持したまま，Plot，因数分解，積分，記号和積，極限を一段広い入力へ接続した。

主な変更点:

- **Plot・Graphics**: `Plot` / `ParametricPlot` / `ListPlot` / `Show`，`PlotRange` / `AspectRatio` / `Ticks` / `PlotPoints`，SVG / EPS / PDF Exportを追加。3次以下のparametric polynomialはexact Bézier，同一affine phaseの`C+A cos+B sin`は円・楕円・楕円弧としてsampling前に認識する
- **Ruleと言語接続**: 第一級式`Rule[lhs,rhs]`と右結合`lhs -> rhs`を追加し，Plot option等を通常Symbolのままconsumer側で解釈する
- **一般因数分解**: `Q[x]`のsquare-free分解，Berlekamp / Cantor–Zassenhaus，複数good primeのfactor-degree絞込み，quadratic Hensel，Zassenhaus再結合，CLD + exact LLLをbounded pipelineとして接続した
- **記号積分**: Hermite reduction / LRT compact residue，`Q(x)`上のRisch differential equation，単一primitive / exponential differential tower，primitive rational caseをexact certificate付きで拡張した
- **記号和・積と極限**: `sum[expr,{i,a,b}]` / `prod[...]`のfinite symbolic iterator，bounded Abramov型有理差分求解，無限遠有理函数・`1^Infinity`・radical相殺等のLimit規則を追加・強化した
- **性能**: `factor`は有限体算法・good prime・Hensel・再結合を入力構造に応じて選択し，`fullSimplify`は構造hash memoと展開量予測で巨大候補を生成前に抑止する。Plotは共通部分式register，変数非依存値の一度だけ評価，exact geometry / 周期短縮，Fresnel奇対称cacheでsampling workを削減する

当該版の詳細な変更履歴は[`CHANGELOG.ja.md`](CHANGELOG.ja.md)の**v1.6.0**を参照。README，Reference，Cheatsheetは現行v1.6.1仕様を記述し，旧版固有の変更説明はCHANGELOGへ集約する。

## 1. まず使う

Windowsでは`mmCal.exe`を起動するだけ。

起動後は `:help` で使い方を確認でき，`:quit` で終了する。数式の途中で括弧が開いていれば次の行に続けられる。`...>` の行で `:cancel` と入力すると，書きかけの式を破棄する。

起動時に表示桁数や既定角度を指定できる。

```text
mmCal --fix 16 --angle Deg
mmCal --angle Rad
mmCal --angle Grad --fix 8
mmCal --layout multi
mmCal --eval "factor[x^2-1]"
mmCal --batch < expressions.txt
mmCal --version
```

- `--fix 16`: 結果を小数点以下**最大16桁(0..1000)**で表示する。末尾の不要な0は省略
- `--angle Deg`: 角度指定のない三角函数を度として扱う
- `--angle Rad`: ラジアン。既定値
- `--angle Grad`: グラード
- `--layout auto|single|multi`: 通常REPLの表示組版。既定`auto`はTTY上でArray/List/`cases`/解集合を構造的に改行し，pipe/redirect時は1行へ退避する
- `--eval expr`: 1式だけ評価し，値だけを標準出力へ出す
- `--batch`: 標準入力を1行1式として同一sessionで順に評価する。
- `-v`, `--version`: `version.h`の`MMCAL_VERSION_STRING`を`mmCal `に続けて表示し，正常終了する
- `--help`, `-h`: 短い起動usageを表示する。函数の詳細は起動後に`:help sin`等で確認する

`--eval` / `--batch`は自動処理用であり，banner・prompt・`Out[...]`・終了挨拶を出さない。値は標準出力，Warning / Errorは標準エラーへ分離する。終了codeは成功`0`，引数`2`，Syntax / ResourceLimit`3`，評価`4`，内部error`5`である。batch modeはerror後も次行を処理し，発生した最大の終了codeを返す。

Linux等ではCMake 3.20以上とGCCまたはClangを用いてソースからビルドできる。

```text
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

CMake生成のMSVC buildでは`MMCAL_PARALLEL_COMPILE=ON`が既定であり，compilerへ`/MP`を付与する。無効化する場合はconfigure時に`-DMMCAL_PARALLEL_COMPILE=OFF`を指定する。GCC / Clangではcompiler固有の並列optionを埋め込まず，`cmake --build ... --parallel`でNinja / Make等のbuild toolへ並列性を委ねる。Unity buildは巨大translation unitのmemory消費とincremental rebuild粒度を悪化させるため既定では使用しない。

## 2. 「正確な値」と「小数表示」は別物

mmCalはexact-firstを基本とする。整数，有理数，有限小数，根号，複素数，記号式は，可能な限りexactな形を保持する。

```text
1/3      -> 1/3
0.125    -> 1/8
sqrt[2]  -> sqrt[2]
```

小数近似が必要な場合は`N[expr,p]`を使う。`p`は有効10進桁数であり，小数点以下の固定桁数ではない。

```text
N[1/3,20]
-> 0.33333333333333333333

N[Pi,30]
-> 3.14159265358979323846264338328
```

exact整数など，近似後も値が厳密に確定している成分は不要な`.0`を付けずに表示する。`:fix`は保存値を変えず，画面上の小数表示だけを変更する。

数値近似は`ExactValue`，`CertifiedInterval`，`VerifiedApproximation`を区別し，`precision`，`accuracy`，`rationalize`，`explain`で状態を確認できる。詳細なenclosure，provenance，停止条件，branch処理はReferenceへ記載する。

## 3. 基本構文

函数呼び出しは角括弧`[]`を使い，丸括弧`()`はグルーピング専用である。

```text
sin[Pi/6]
log[10,1000]
(x+1)^2
2Pi
```

Arrayや一般のbrace containerは`{...}`を使う。

```text
{1,2,3}
{{1,2},{3,4}}
```

代入・比較・条件式，暗黙乗算，literal，演算子優先順位などの詳細はCheatsheet / Referenceを参照。option等に使う第一級式`Rule`は`Rule[lhs,rhs]`または右結合の`lhs -> rhs`で記述する。

## 4. 角度

既定はラジアンである。`angleMode`でセッション既定を変更でき，`Deg` / `Rad` / `Grad`を式中で明示することもできる。

角度単位名は`--angle`を含めて`Deg`・`Rad`・`Grad`だけである。旧単位名`m`・`mm`・`cm`・`inch`・`deg`・`rad`・`grad`は通常の記号となり，`2m^2`は`2*m^2`を表す。勾配函数`grad[...]`は引き続き使用できる。

```text
sin[Pi/6]
angleMode[Deg]
sin[30]
sin[30 Deg]
```

角度変換函数: `DtoR`, `DtoG`, `RtoD`, `RtoG`, `GtoD`, `GtoR`

## 5. 変数・ユーザー函数

```text
x:=2
f[t]:=t^2+1
f[4]
-> 17
```

定義・セッション操作: `Defs`, `UnDef`, `Clear`, `Exit`

詳細な評価規則とscopeはReferenceを参照。

## 6. 入出力履歴

直前の成功出力は`%`，直前の入力は`@`で参照できる。`%%` / `@@`のように遡ることもできる。

正式な履歴函数は`In[n]` / `Out[n]`であり，正の添字は絶対番号，負の添字は相対参照である。

```text
Out[-1]
In[-1]
```

`Out`は保存済み出力を返し，`In`は保存済み入力を現在の定義環境で再評価する。詳細はReferenceを参照。

## 7. 主な数学機能

以下は主なcanonical函数名である。aliasを含む完全な一覧は`:help functions`，使用例はCheatsheet，正確な引数形式と定義域はReferenceを参照。

### 数値・複素数

`N`, `precision`, `accuracy`, `rationalize`, `explain`, `sqrt`, `cbrt`, `abs`, `sign`, `re`, `im`, `conj`, `arg`, `cis`, `polar`, `proj`, `hypot`, `fma`, `clamp`

### 初等函数

`exp`, `expm1`, `expc`, `log`, `log1p`, `log2`, `log10`

`sin`, `cos`, `tan`, `cot`, `sec`, `csc`, `asin`, `acos`, `atan`, `atan2`

`sinh`, `cosh`, `tanh`, `csch`, `sech`, `coth`, `asinh`, `acosh`, `atanh`

`sinc`, `cosc`, `tanc`, `sinhc`, `tanhc`

### 整数・離散数学

`floor`, `ceil`, `trunc`, `round`, `frac`, `gcd`, `lcm`, `mod`, `rem`, `quotient`

`bitand`, `bitor`, `bitxor`, `bitnot`, `bitshiftl`, `bitshiftr`, `bitlength`, `bitcount`, `bitget`

`isprime`, `nextprime`, `prevprime`, `factorint`, `totient`, `perm`, `comb`, `fib`, `nextpow2`

### 記号計算・微積分

`simplify`, `fullSimplify`, `expand`, `factor`, `collect`, `cases`

`series`, `normal`, `toNormal`

`D`, `implicitD`, `inverseD`, `parametricD`, `diff`, `integrate`, `nintegrate`, `limit`

`solve`, `root`, `groebnerBasis`, `polynomialReduce`, `element`, `if`

### 特殊函数

`gamma`, `lgamma`, `beta`, `betaln`, `ibeta`, `binom`, `fallingfact`, `risingfact`

`erf`, `erfc`, `zeta`, `digamma`, `trigamma`, `lambertw`

`fresnelc`, `fresnels`, `hypergeometric1F1`, `hypergeometric2F1`

`ellipticF`, `ellipticE`, `ellipticPi`

`Ei`, `Si`, `Ci`, `li`, `polylog`

完全に解けない記号計算では，安全でない推測をせずWarningと未評価式を返す場合がある。

## 8. Array・行列・ベクトル・統計

### Array・列操作

`dimensions`, `arrayRank`, `length`, `at`, `reshape`, `zeros`, `identity`

`range`, `table`, `map`, `sum`, `prod`, `min`, `max`

添字は0-basedである。

### 行列・線形代数

`transpose`, `conjugateTranspose`, `madd`, `dot`, `det`, `inverse`, `rref`, `matrixRank`

`solveLinear`, `nullSpace`, `luDecomposition`, `qrDecomposition`, `svd`

`conditionNumber`, `leastSquares`, `pseudoInverse`

`characteristicPolynomial`, `eigenvalues`, `eigenvectors`, `eigensystem`

`trace`, `rows`, `cols`, `diag`

### ベクトル

`cross`, `norm`, `manhattanDistance`, `distance`, `normalize`

`projection`, `rejection`, `vectorAngle`, `reflectNormal`, `reflectAxis`

`inner`, `outer`, `orthogonalQ`, `orthonormalQ`, `linearIndependentQ`, `gramSchmidt`

### Vector Calculus

`grad`, `divergence`, `curl`, `laplacian`, `jacobian`, `hessian`, `directionalDerivative`

### 統計

`mean`, `median`, `mode`, `quantile`, `percentile`

`var`, `vars`, `stddev`, `stddevs`, `geomean`, `harmmean`, `rms`

`mad`, `madR`, `skew`, `kurtp`, `kurts`, `cv`, `stderr`, `zscore`, `iqr`

`trimmean`, `winsor`, `winsorR`, `cov`, `corr`, `corrspearman`, `percentrank`

Array・線形代数・統計のexact / finite-precision挙動やshape条件はReferenceを参照。

## 9. FFT・乱数

信号処理: `dft`, `fft`, `ifft`, `convolve`

乱数: `randSeed`, `rand`, `randint`, `choice`, `randn`

乱数はセッション状態を持ち，同じseedで同じ列を再現できる。暗号用途ではない。

## 10. Plot・Graphics・Export

描画・合成・vector出力: `Plot`, `ParametricPlot`, `ListPlot`, `Show`, `Export`

```text
Plot[sin[x],{x,-Pi,Pi}]
ParametricPlot[{cos[t],sin[t]},{t,0,2Pi}]
ListPlot[{{0,0},{1,1},{2,4}},Joined -> True]
Export[Plot[sin[x],{x,-Pi,Pi}],"sin.svg"]
```

主なoptionは`PlotRange`, `AspectRatio`, `Ticks`, `PlotPoints`で，`lhs -> rhs`のRuleとして渡す。SVG / EPS / PDF / PNG / WebPへ出力できる。PNG / WebPは既定254 dpi・2× supersampling・白背景で，`DPI` / `ImageSize` / `Antialiasing` / `Background`をExport optionとして指定できる。`Background->None`で透明背景になる。PNGはscanline filter，bounded 32 KiB LZ77，3-byte hashを基準にしたbounded探索と条件付き8-byte hash候補比較，2-token局所lazy parsing，dynamic Huffman DEFLATEを用いる。WebPはcorrectness-firstのlossless VP8Lで，pixel単位のbounded LZ77 backward reference，短いmatch向けの1 pixel lazy matching，16-entry color cacheに加えてPredictor TransformとSubtract Green Transformを利用する。G/length/cache・R・B・A・distanceの5 prefix treeは実token頻度からcanonical Huffman codeを構築し，code-length列もrepeat codeで圧縮する。Predictorは16×16 blockごとにVP8Lの14 modeを評価し，Subtract Greenは各pixelのR/BからGをmodulo-256で減算する。無変換 / Predictor / Subtract Green / Subtract Green+Predictorを実際に符号化し，最小payloadだけを採用する。exact geometry，sampling，不連続点，canvas寸法，`toNormal`等の詳細はReferenceを参照。

## 11. Warningについて

`D`, `integrate`, `limit`, `solve`, `N`などは，現在の実装で安全に結果を確定できない場合，誤った値を作らずWarningと未評価式を返すことがある。

Warningは「その式が答え」という意味ではなく，未解決・条件不足・precision不足・backend未対応などを利用者へ通知するためのものである。分類の詳細はReferenceを参照。

## 12. CLI help / 表示設定

```text
:help
:help sin
:help functions
:help constants
:fix 16
:fix off
:layout auto
:layout single
:layout multi
:status
:quit
:exit
```

`:help functions`で現在利用可能なcanonical函数名とcallable aliasを一覧できる。`:help <function>`は入力形式と例を表示する。

`:fix`は表示上の小数桁，`:layout`はREPLの組版だけを変更する。`:status`は現在のsession状態を表示する。

## 13. 名前について

通常の数学函数は小文字をcanonical名とする。

```text
sin cos log sqrt integrate solve
```

短い記号演算・セッション操作には固有名を使う。

```text
D N In Out Exit Clear Defs UnDef
```

aliasを含む現在の名前一覧は`:help functions`を参照。

## 14. 詳細資料

- `docs/reference.ja.md` — 函数・構文・現在仕様の詳細
- `docs/mathematics.md` — 定義域，主値，数値計算の数学方針
- `docs/architecture.md` — 開発者向け内部構造
- `docs/grammar.ebnf` — 文法の機械可読な概要
- `docs/multiprecision_implementation.ja.md` — 多倍長整数・任意精度・保証付き評価の実装詳細
- `docs/performance_optimization.ja.md` — 採用・棄却した高速化と実測根拠
- `docs/evaluation_budget.ja.md` — 評価資源上限，cancellation，telemetry，diagnostic契約
- `CHANGELOG.ja.md` — releaseごとの主要変更

## 15. ライセンスと商標

ソースコードは**BSD 3-Clause License**で提供する。商用利用，改変，再配布，組込み利用を含む著作権上の許諾条件は`LICENSE`を参照。

**mmCalの名称・公式ロゴ等のブランド利用は，ソースコードのライセンスとは別に`TRADEMARKS.ja.md`で扱う。**
独立したGUI，fork，商用製品等を作ること自体を制限するものではなく，第三者製品を公式mmCalそのもの・公式認定品であるかのように表示しないための方針である。

- [BSD 3-Clause License](LICENSE)
- [商標・ブランドポリシー](TRADEMARKS.ja.md)

学術論文や製品等でmmCalを利用した場合，ライセンス上の追加義務ではないが，使用した旨を記載していただけると嬉しい。

## 16. テスト・制作環境

2026-10-14の積分高速化後，内部回帰は9群・73スイート・**10441 / 10441 assertion**，black boxは16ファイル・**3515 / 3515入力**，CLI automationは**27 / 27**，実行器は**38 / 38検査メソッド**，Engine workflowsは**16 / 16**をLinux GCCで確認した。必要性・重複・残る不足・群ごとの実行方法は[テストの構成と点検](docs/testing.ja.md)，公開CLIのデータとセッション規約は[black box](test_set/README.md)に記す。
exact算術，境界値，定義域，エラー分類，formatterの再入力性，数値近似の保証区間などを重点的に検証している。
さらに`mmCal.Benchmarks`を独立projectとして用意し，固定seedのランダム正当性試験，算法閾値 sweep，巨大数・高精度函数の性能比較を通常testから分離して実行できる。

主なWindows開発環境:

- Windows 10 1909
- Intel Core i7-9800X
- Visual Studio Community 2026 / MSVC

LinuxではGCCおよびClangによるビルド・テストも行っている。

ドキュメント整理，実装方針の検討，テスト設計，および積分規則などのMathKnowledge整理にはLLMを補助的に利用している。

## 17. 備考

本プロジェクトは，厳密な演算子意味論と実用的な数式評価の両立を目指している。
研究・設計・製造現場などで，軽量なCLIとして簡便に利用できることも目的としている。

そして，私が欲しいものを作っているだけである。

## 18. 免責事項

本ソフトウェアはBSD 3-Clause Licenseに定めるとおり，**現状のまま（AS IS）** 提供される。
商業的利用の適合性，特定目的への適合性，非侵害など，明示または黙示の保証は一切ありません。
著者または著作権者は，契約，不法行為，その他の理由で発生する，または発生したソフトウェアに関連するすべての請求，損害，またはその他の責任に対して，一切責任を負いません。

本ソフトウェアを使用することにより，ソフトウェアの使用に関して発生するすべてのリスクは自己責任であることを認め，自動的に同意したことになります。
著者は，データの損失，システムの不具合，その他ソフトウェアの使用によって生じた損害について一切責任を負いません。

正式な条件および免責事項は`LICENSE`を参照。

## 謝辞

このツール開発のきっかけとなった過去の自分，学びの園であった大学と教授殿，そして実使用環境となっている現職場に感謝の意を表します。

また、数値計算は一部[DLMF](https://dlmf.nist.gov/)を参考に実装してる。著者の皆様に深く感謝申し上げる。

## 要望等

要望・不具合報告・実装提案等はGitHubへ投げてください。大歓迎です🍀

## 将来のお話

- `for`的なものは欲しいよね
