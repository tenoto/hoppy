# Vela X-1（XRISM ObsID 300057020）の設定例

この例は新しい `hoppy` のユーザー視点で、**ダウンロード済みの ObsID を外部に置いたまま**処理するためのひな形です。手元のファイルが `~/work/research/xray/heasarc/xrism/300057020/` にあることを前提にします。配布した設定値は仮の出発点です。観測窓、天体中心、ゲイン、源・背景領域を観測ごとに確かめてください。

## 1. プロジェクトを作る

HOPPY リポジトリのルートで実行します。

```bash
project="$HOME/work/test/vela_300057020"
mkdir -p "$project"
cp -R examples/vela_300057020/. "$project/"
```

コピーされた `$project/user_config.yaml` の `archive_root` に、入力 ObsID の親ディレクトリを指定します。この例では `~/work/research/xray/heasarc` です。ホームの隠し設定ファイルは不要です。登録記録は `$project/records/xrism/300057020/` に保存され、入力フォルダに何も追加しません。

## 2. 元ファイルを確認して登録する

HEASoft の環境（Mac の `hea` など）を用意し、HOPPY を有効にします。

```bash
ls "$HOME/work/research/xray/heasarc/xrism/300057020/resolve/event_uf"
ls "$HOME/work/research/xray/heasarc/xrism/300057020/xtend/event_uf"
hoppy xrism register --project-root "$project" --obsid 300057020 --dry-run
hoppy xrism register --project-root "$project" --obsid 300057020
```

既存の `$project/records/xrism/300057020/download.yaml` があれば二重登録せず、先にその記録の ObsID と中身を調べてください。登録はアーカイブ全体のハッシュを記録します。`auxil`、Resolve の `px5000`、Xtend の unfiltered event があることを確認します。

## 3. Resolve を工程ごとに実行する

```bash
hoppy xrism resolve --project-root "$project" --config "$project/pipeline_resolve.yaml" --step 01 --dry-run
hoppy xrism resolve --project-root "$project" --config "$project/pipeline_resolve.yaml" --step 01 --execute
```

01 の HTML とログを確認してから、`--step 02`、`03`、`04`、`05`、`05b`、`06`、`07` へ進みます。05b には NXB データベースが必要です。`scripts/300057020_reference/quality_review.yaml` は「未レビュー」のまま配布しているので、実際のログ・ゲイン報告を見て記入してください。

## 4. Xtend を独立に進める

```bash
hoppy xrism xtend --project-root "$project" --config "$project/pipeline_xtend.yaml" --step 01 --dry-run
hoppy xrism xtend --project-root "$project" --config "$project/pipeline_xtend.yaml" --step prepare --execute
```

`prepare` は Xtend 01–03 を実行して候補領域を出します。`$project/process/xrism/300057020/xtend/index.html` から DET/SKY 図を確認します。04 を実行する前に、`pipeline_xtend.yaml` の `extraction.event_file` を、採用した 01 の実際の Xtend イベントファイル名に置き換え、`background_candidate` を確認済みの候補名に書き換えてください。自動境界を使う設定でも科学的レビューが必要です。

```bash
hoppy xrism xtend --project-root "$project" --config "$project/pipeline_xtend.yaml" --step 04 --dry-run
```

確認後 `--execute` に変え、05、06、07 の順に進めます。生成物の一覧は `$project/process/index.html`、ObsID の二装置の入口は `$project/process/xrism/300057020/index.html` にあります。

## 5. Resolve Fe Kα の独立した解析

Resolve の 04、05、05b が完了したら、`fe_ka_fit.yaml` の ObsID、フィット範囲、表示範囲を確認します。PyXspec が使える Python を指定します。この工程は `process/` に追加せず、`analysis/xrism/300057020/resolve/` に日時付きの新しい試行を記録します。

```bash
export HOPPY_XSPEC_PYTHON="$(command -v python)"  # HEASoft の PyXspec を import できる Python
hoppy xrism fe-ka-fit --project-root "$project" --config "$project/fe_ka_fit.yaml" --dry-run
hoppy xrism fe-ka-fit --project-root "$project" --config "$project/fe_ka_fit.yaml" --execute
```

先に `python -c 'import xspec; print(xspec.Xset.version)'` で PyXspec を確認してください。HOPPY の仮想環境で `hoppy` を実行する場合も、`HOPPY_XSPEC_PYTHON` は HEASoft の Python に指定します。出力は `analysis/xrism/300057020/resolve/index.html` から参照できます。NXB は図に比較表示するだけで、XSPEC で差し引きも背景モデルへの組み込みもしません。フィットは未減算の Hp スペクトルに C-stat を適用し、Velocity と Redshift を自由パラメータにします。

Fe Kβ を同じ Hp データから独立にフィットするには、`fe_kb_fit.yaml` をコピーしたプロジェクトで次を実行します。

```bash
hoppy xrism fe-kb-fit --project-root "$project" --config "$project/fe_kb_fit.yaml" --dry-run
hoppy xrism fe-kb-fit --project-root "$project" --config "$project/fe_kb_fit.yaml" --execute
```

XSPEC の `powerlaw+zbfekblor` を 7.00–7.18 keV に適用します。初期速度幅と redshift は Fe Kα と同じですが、**両者のパラメータを自動的に結合しません**。弱い Fe Kβ 輝線では幅と赤方偏移が拘束されない可能性があります。7 keV 近傍の Fe XXVI、連続成分、NXB とゲインを確認してから解釈してください。結果は同じ `analysis/xrism/300057020/resolve/index.html` に Fe Kα と並びます。

## 注意

この環境では `300057020` の実データと HEASoft/CALDB を使った全工程は実行していません。例の先頭から実データで検証し、異常があれば `step.yaml`、`results.yaml`、`logs/` と図を確認してください。
