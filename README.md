# HOPPY — X線衛星データ解析の処理記録を残す Python ライブラリ

HOPPY (High-energy Observatory Pipelines via PYthon) は、衛星ごとの再処理と、観測から得たイベント・ライトカーブ・スペクトルの解析を、再実行可能な工程として記録するためのライブラリです。現在の `0.3.0a1` は **XRISM/Resolve と XRISM/Xtend の実験的な統合版**です。3C 273 と Vela X-1 の解析から組み立てたコードであり、他の ObsID にそのまま適用できる科学的レシピではありません。

各工程では、実行前の確認（dry run）、入力と出力の検証、設定と実行結果の YAML、ログ、および閲覧用 HTML を用意します。「処理完了」はファイルと実行結果の機械的検証を意味し、天体物理学的な妥当性の承認ではありません。ゲイン、pile-up、背景、CCD の境界、点源応答などは観測ごとに確認してください。

## 動作環境

- Python 3.10 以上。開発・オフライン試験には Python 3.12 を使用しました。
- Python 依存: Astropy、NumPy、Matplotlib、PyYAML。`pip install -e .` で導入します。
- 実データ処理: HEASoft と XRISM 用 FTOOLS、XRISM CALDB。使用した実績は HEASoft 6.37.1 と対応するローカル CALDB です。CALDB が**最新であること**はこのライブラリだけでは証明しません。
- スペクトルフィット: HEASoft に付属する PyXspec を使える Python と、QDP/PLT、PDF・PNG 変換用の Ghostscript。必要に応じて `HOPPY_XSPEC_PYTHON` と `HOPPY_GS` を設定してください。
- macOS で HEASoft を使う場合、事前にご自身の環境の `hea` 等で `HEADAS`、`CALDB`、`PFILES` を初期化します。HEASoft と CALDB は `pip` のインストール対象ではありません。

## インストール

```bash
git clone https://github.com/tenoto/hoppy.git
cd hoppy
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .
hoppy --version
```

リリースブランチを試す場合は、チェックアウトしたバージョン `0.3.0a1` と `hoppy --version` が一致することを確認してください。古い `hoppy` を同じ環境に入れている場合は、新しい仮想環境を作ってください。

## プロジェクトと保存先

コードのリポジトリと観測データのプロジェクトは分けます。例えば `~/work/test/hoppy` と `~/work/test/xrayproj` です。GitHub にアップロードするのはライブラリと設定例で、観測データや数十 GB のレスポンス類は含めません。

```text
xrayproj/
├── archive/xrism/<ObsID>/     # ダウンロードした原データ。改変しない
├── archive/xrism/nxb/v3/      # Resolve の外部 NXB データベース
├── process/
│   ├── index.html             # 全 ObsID の一覧
│   └── xrism/<ObsID>/
│       ├── index.html         # この ObsID の工程一覧
│       ├── workflow.yaml      # 試行履歴と採用済み工程
│       ├── 01_reprocess_YYMMDDhhmm/
│       ├── ...
│       ├── 30_xtd_reprocess_YYMMDDhhmm/
│       └── 36_xtd_fit_YYMMDDhhmm/
├── analysis/                  # 将来の複数 ObsID 解析
├── pipeline_3c273.yaml       # 観測ごとの設定
└── scripts/                   # 観測固有の確認資料など
```

工程ごとに通常 `config.yaml`、`step.yaml`、`results.yaml` と `index.html` を置き、生成物を `output/`、ログを `logs/` に置きます。同じ工程をやり直すと新しい日時のディレクトリを作り、過去の試行は保持します。参照入力が変わった工程は stale として扱います。

`examples/xrayproj/` には **3C 273 と Vela X-1 専用の設定例**があります。使うときは設定と `scripts/` の確認資料を実際の `xrayproj` へコピーし、座標、選別条件、品質レビュー、領域を自分の観測に合わせて確認してください。Xtend の `xtend_3c273.yaml` は検討用の領域候補を含み、科学的な承認済み領域ではありません。

## ダウンロード

```bash
hea
hoppy xrism download --obsid 000145000 --scope all \
  --project-root "$HOME/work/test/xrayproj" --dry-run
hoppy xrism download --obsid 000145000 --scope all \
  --project-root "$HOME/work/test/xrayproj"
```

`--scope all` は auxil、log、resolve、xtend を対象にします。ダウンロードの一覧・ハッシュを `archive/xrism/<ObsID>/.hoppy/download.yaml` に記録します。Xtend 工程には Xtend イベントと auxil が必要です。既に手元にあるアーカイブを使う場合も、マニフェストとの整合を確認してください。

## Resolve の工程

| 番号 | 内容 |
| --- | --- |
| 01 | xapipeline による再処理（stage 1–2） |
| 02 | `rslbratios` による選別前後の診断 |
| 03 | PI、rise-time、proximity、ピクセル、Hp などの段階的選別と比較図 |
| 04 | ライトカーブとスペクトル抽出 |
| 05 | RMF、露出マップ、ARF |
| 05b | `rslnxbgen` による Resolve NXB（外部データベースが必要） |
| 06 | ゲイン・観測固有の異常・応答などの quicklook |
| 07 | PyXspec による単純モデルフィットと PDF/PNG 図 |

3C 273/Vela X-1 の既存レシピは Resolve Hp、ピクセル 12 と 27 の除外などを明示的に扱います。現在の Resolve 設定検証にはこの二つの ObsID に関する仮定が残っています。新たな ObsID にはコードと品質判断の拡張が必要です。例：

```bash
hoppy xrism resolve --project-root "$HOME/work/test/xrayproj" \
  --config "$HOME/work/test/xrayproj/pipeline_3c273.yaml" --step 01 --dry-run
hoppy xrism resolve --project-root "$HOME/work/test/xrayproj" \
  --config "$HOME/work/test/xrayproj/pipeline_3c273.yaml" --step 01 --execute
```

続きは `--step 02`、`03`、`04`、`05`、`05b`、`06`、`07` の順です。`--step all` を使う前に設定と必要な CALDB/NXB を点検してください。`--reset --execute` は当該 ObsID の `process` を削除するため、必要な履歴を保存してから利用してください。

## Xtend の工程

| 番号 | 内容 |
| --- | --- |
| 30 | Xtend イベント再処理 |
| 31 | SKY/DET イメージの作成 |
| 32 | DET 座標で天体中心・背景候補の提案 |
| 33 | 観測窓や不良ピクセルの確認を経て source/background を抽出し、ライトカーブを作る |
| 34 | source/background PI、RMF、露出マップ、点源 ARF とスペクトル比較図 |
| 35 | FITS、GTI、応答、領域の自動整合性確認と目視確認項目の HTML 表 |
| 36 | ローカル背景を用いた XSPEC W-stat フィットと QDP/PDF/PNG 図 |

```bash
hoppy xrism xtend --project-root "$HOME/work/test/xrayproj" \
  --config "$HOME/work/test/xrayproj/xtend_3c273.yaml" --step 35 --dry-run
hoppy xrism xtend --project-root "$HOME/work/test/xrayproj" \
  --config "$HOME/work/test/xrayproj/xtend_3c273.yaml" --step 35 --execute
```

まず 30–34 を順に実行する必要があります。32 の候補が観測の形状・ソース位置・背景汚染に適切かを確認してください。33 の `auto_badimg` は探索的抽出として記録されます。35 が完了しても `science_validation: manual_review_pending` であり、36 の統計的な収束は天体物理学的な保証になりません。3C 273 の先行試行で、1–12 keV の背景寄与は source の約 0.37% でしたが、pile-up や残差の構造は別途検討します。

## テストと公開前の確認

```bash
python -m pip install pytest build
python -m pytest -q tests
python validation/xtend/check_xtend.py
python -m build
```

オフライン試験は HEASoft 本体・CALDB・実観測における科学的な正しさを検証しません。実データの dry run と工程別の出力・ログ確認は Mac 上で行ってください。`examples/` の設定と参照資料に含まれる観測固有の判断も、公開前に再確認してください。

## 開発方針と謝辞

共通の入出力、実行記録、HTML 表は `src/hoppy/execution/` にまとめ、装置固有の処理は `src/hoppy/missions/xrism/` に置きます。各工程の入出力と設定を可視化し、ブラックボックス化しない構成を目指します。解析手順は XRISM の公式マニュアルと使用時点の HEASoft/CALDB に照らして更新してください。ライセンスは MIT（`LICENSE`）。
