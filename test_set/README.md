# mmCal ブラックボックステスト

このディレクトリは，mmCal の public CLI を介して exact arithmetic，symbolic evaluation，certified numerical evaluation，calculus，special functions，matrix/statistics，definedness/error semantics を横断確認するブラックボックステスト集合である。

テストファイルは10本へ整理しており，v1.6.1時点では合計2762ケースである。certified numerical audit，performance/capability監査，微積分・仮定推論，exact FFT等で見つかった回帰を継続して追加する。

## 実行方法

`test_set` ディレクトリで実行する。

```powershell
py tester.py --exe "..\..\build\x64\Release\mmCal.exe"
```

実行ファイルを省略した場合は，`MMCAL_EXE` 環境変数と一般的なbuild出力先を順に探索する。

CLI自動処理contractは，通常の対話protocolとは別に検証する。

```powershell
py cli_automation_tests.py --exe "..\..\build\x64\Release\mmCal.exe"
```

このtestは `--eval`，`--batch`，`--version`，stdout/stderr分離，held-result Warning，終了code，batchのsession保持とerror後継続，巨大Parser入力が `ResourceLimitError` で安全に停止することを確認する。

## ファイル構成

| ファイル | 主な対象 | ケース数 |
|---|---|---:|
| `test00_legacy_scalar.txt` | 旧fixed表示，syntax，実数，複素数 | 425 |
| `test01_legacy_numeric.txt` | statistics，matrix/linear algebra | 353 |
| `test02_legacy_errors.txt` | 旧error/exception回帰 | 165 |
| `test03_language_runtime.txt` | core syntax，angle mode，numeric lexer，history，iteration，variables | 182 |
| `test04_exact_arithmetic_algebra.txt` | BigInt/Rational，exact complex/algebraic，number theory，number fields，cyclotomic FFT | 270 |
| `test05_approximation_certification.txt` | `N`，Precision/Accuracy，explain，InformationEnclosure，branch/backend audit | 171 |
| `test06_calculus_solver.txt` | symbolic/numerical calculus，Solve，Lambert W，Series / toNormal，Plot/Rule/記号和積 | 509 |
| `test07_special_functions.txt` | gamma系，hypergeometric，elliptic，polylog等 | 142 |
| `test08_boundary_errors.txt` | 詳細なdomain/boundary/error message contract | 86 |
| `test09_semantics_audit.txt` | semantic coherence，definedness-preserving simplification，横断audit | 459 |

合計は2762ケースである。v1.6.1のLinux Release（GCC，LTO off）検証では2762 / 2762 PASSを確認した。内部回帰5526 / 5526，CLI automation 22 / 22も通過した。

## `# @session` と隔離性

物理ファイルを統合しても，従来の「テストファイルごとに新しいmmCal processを起動する」隔離性は失わない。`tester.py` は次のdirectiveを認識する。

```text
# @session
```

これ以降を新しいmmCal processで実行する。起動引数も同時に指定できる。

```text
# @session --fix 15 --angle deg
```

したがって，変数定義，`angleMode`，history，diagnostics等は隣のsessionへ漏れない。

従来形式の

```text
# @args --fix 15 --angle deg
```

も互換性のため引き続き利用可能である。ただし，そのsession内でテストケースが始まる前に置く必要がある。ケース開始後に別の起動条件へ切り替える場合は `# @session` を使う。

## テスト記法

```text
expression ==> expected
expression =>  expected
expression =>> expected
```

`==>` は正規化後のexact比較，`=>` はstrict numeric比較，`=>>` はloose numeric比較である。`Error` または具体的な `DomainError` 等も既存どおり利用できる。

## 追加したcertification回帰

今回の整理では，単なるファイル結合だけでなく，直近のcertified numerical auditで実際に発見された欠陥をblack-box側にも固定した。

- `N[Ci[120+I],20]` のwhole-complex precision certification
- finite-precision negative-real `digamma` / `trigamma` のcomplex recurrence
- finite-precision negative-real `Ci` のprincipal complex value
- negative/complex `li` のprincipal backend
- closed `N[...]` を含む `diff` / `nintegrate` のprecision provenance
- inverse-function branchから安全に離れた領域でのmean-value enclosure精度
- complex `z` に対するterminating `1F1` / `2F1` のexact polynomial化
- exact `2F1` principal-cut pointのcomplex continuation
- approximate terminating valueの `0.0` / `2.0` 表示contract
- Gaussian `nintegrate`の`[-1,1]`，`[-5,5]`，`[-10,10]` certified corpus
- generic Gammaの600桁境界
- resource／backend上限で保持された`expand` / `isprime`のcanonical値

branch ambiguityそのものの `N::precision` / `N::unsupported` 分類は，public CLIの文字列表現だけでなく内部diagnostic codeを検査する必要があるため，C++ unit testと `mmCal.Benchmarks --certification-boundaries` が主たるoracleである。black-box testでは値・保持式・precision metadataとして安定して観測できるものを固定する。

## shape・全体健全性監査

`test09_semantics_audit.txt`に空配列・可変長返値の横断ケースを追加した。brace literal / `table` / `map`の結果一致，最長共通次元，空次元を保持する`D` / `N` / `integrate` / Series，副作用の実行回数，iterator復元，巨大な空shapeの予算・表示，`toNormal`の保存後安定性を確認する。内部回帰では，深さ4までの全90個の空shapeに対して表示再入力と5種類の変換を検査し，高rankの空metadataも再入力可能であることを確認する。

全体検査では既存のランダム算術・数値460ケース，文法生成式512ケース（最大深さ8），数値保証境界128ケース（seed `20261003`）も通過した。Engine実行ファイルではhandshake，shape正規化，error後復元，終了を含む8応答を検査した。旧boundary期待値の負の微分次数は，現行実装のnumeric domain違反に合わせて`DomainError`とする。型・構造が不正な微分指定の`TypeError`検査は維持する。

## 性能監査

black-boxのPASS/FAILとは独立に，遅い物理test fileを確認する場合は次を使用する。

```powershell
py tester.py --exe "..\..\build\x64\Release\mmCal.exe" --timings 10
```

`--timings`だけなら上位10ファイル，`--timings N`なら上位Nファイルについて，同一物理ファイル内の全isolated sessionのmmCal process wall timeを合算して表示する。これはoptimization対象を探すためのprofiling signalであり，test結果やtimeout判定には影響しない。

個別ファイルだけ実行する場合は通常どおり指定する。

```powershell
py tester.py --exe "..\..\build\x64\Release\mmCal.exe" test05_approximation_certification.txt
```

## 旧ファイルからの対応

| 新ファイル | 統合した旧ファイル |
|---|---|
| `test00_legacy_scalar.txt` | 425 |
| `test01_legacy_numeric.txt` | 353 |
| `test02_legacy_errors.txt` | 165 |
| `test03_language_runtime.txt` | 161 |
| `test04_exact_arithmetic_algebra.txt` | 225 |
| `test05_approximation_certification.txt` | 170 |
| `test06_calculus_solver.txt` | 238 |
| `test07_special_functions.txt` | 139 |
| `test08_boundary_errors.txt` | 86 |
| `test09_semantics_audit.txt` | 202 |
