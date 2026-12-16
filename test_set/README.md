# mmCal 公開CLIのblack box

[English](README.en.md) / [内部検査・必要性と不足の点検](../docs/testing.ja.md)

公開構文，厳密値の表示，数値，エラー，定義と履歴を検査する。実行対象は `suites.json` に登録した `cases/` 内のファイルである。各スイートの最新の入力数とセッション数は `--list` で確認できる。

## 実行

リポジトリのルートから実行する。

```powershell
py test_set/tester.py --list
py test_set/tester.py --exe .\build\x64\Release\mmCal.exe
py test_set/tester.py --exe .\build\x64\Release\mmCal.exe --group calculus --timings
py test_set/tester.py --exe .\build\x64\Release\mmCal.exe --suite integration_definite
py test_set/runner_tests.py
py test_set/cli_automation_tests.py --exe .\build\x64\Release\mmCal.exe
```

一覧は実際の入力から件数とセッション数を計算する。`--list`には実行ファイルが不要である。`--group`と`--suite`の複数指定は和集合を1回ずつ実行する。登録名の誤りと，登録されたファイルの欠落は終了code 2となる。

入力ファイルやglobを直接指定することもできる。この指定と群・スイート選択は併用しない。

```powershell
py test_set/tester.py --exe .\build\x64\Release\mmCal.exe 'test_set/cases/integration_*.txt'
```

実行ファイルは `--exe`，`MMCAL_EXE`，一般的なビルド出力先の順に探す。Linux の CMake ビルドでは `build/mmCal.out` も検索する。`--timeout` はプロセスごとの制限時間を秒で指定する。

各 mmCal プロセスは専用の一時ディレクトリで実行する。`Export` に相対パスを指定した場合，出力ファイルはプロセス終了時に一時ディレクトリとともに削除される。呼び出し元と同名のファイルがあっても，テスト結果と混在しない。

## 構成

| スイート・ファイル名（`cases/名前.txt`） | 群 |
|---|---|
| `language_runtime` | `language` |
| `arithmetic_algebra` | `algebra` |
| `arrays_linear_algebra` | `algebra` |
| `statistics` | `functions` |
| `approximation_certification` | `certification` |
| `differentiation` | `calculus` |
| `integration_primitives` | `calculus` |
| `integration_definite` | `calculus` |
| `numerical_calculus` | `calculus` |
| `limits_series` | `calculus` |
| `solver` | `algebra` |
| `special_functions` | `functions` |
| `plot_geometry` | `geometry` |
| `domain_semantics` | `semantics` |
| `errors` | `language` |
| `composition` | `session` |

複数機能を保存・再評価する一連の操作は`composition`へ置く。単なる函数名の検索だけでケースを分割しない。新しいケースは責務に合うファイルへ追加し，必要なら独立したセッションを作る。新しいファイルは`suites.json`へも登録する。既定実行はこの登録集合だけを使用する。

## セッションと比較

```text
# @session --fix 15 --angle Deg
expression ==> expected
expression => expected
expression =>> expected
```

`# @session` ごとに新しい mmCal プロセスを起動する。セッション内の入力順，代入，履歴，角度設定は保持する。`# @args` はケース開始前に限り使用できる。`==>` は字句ごとに照合し，表示上の空白や改行を許容する。積 `a b` と変数 `ab`，文字列内の空白は区別する。`=>` と `=>>` は数値比較で，それぞれの相対許容値は 1e-10 と 1e-6，絶対許容値はともに 1e-10 である。

`# @session --eval` では，各式を独立したプロセスに渡す。閉じ括弧や引用符が欠けた式にも入力末尾が確定し，構文エラーの文面と終了コードを検証できる。

`DomainError`等の種類，または`DomainError: message`形式で分類・メッセージを固定できる。汎用`Error`も使用できるが，`InternalError`は受理しない。現在のデータに汎用`Error`期待値はない。入力の不正記法，空ファイル，activeケースがない選択，プロセス異常終了，REPL protocol不一致は成功にしない。expectedの`skip`は評価対象から外れるため，後続の状態を作るsetup行へ使わない。

`--timings [N]`はファイルとセッションの遅い順を表示する。結果の正しさと速度は別に確認する。CLI automationは対話REPLと別に，eval/batch，stdout/stderr，終了code，held warning，error後継続，資源停止を検査する。

## 期待値の更新

入力中のexpectedを実測値で一括更新しない。値・必要な定義域・保持理由を確認し，表示が変わっただけの場合も数学的同値性と再入力後の振る舞いを確認する。詳細な必要性・残る不足・内部とEngineの検証は[テスト全体の点検](../docs/testing.ja.md)に記す。
