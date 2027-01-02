# HOPPY: High-energy Observatory Pipelines via PYthon

HOPPY（ホッピー、High-energy Observatory Pipelines via PYthon）は、複数の X 線天文衛星の観測データについて、再処理からイベント選別、ライトカーブ、スペクトル、応答、簡易フィットまでをステップごとに記録し、将来的に統合的なスペクトル解析や時系列解析へつなげるための Python パッケージです。現在実装している観測処理は XRISM/Resolve と XRISM/Xtend です。

各工程では、実行前の確認（dry run）、入力と出力の検証、設定と実行結果の YAML、ログ、および閲覧用 HTML を用意します。`complete` は科学的な承認を意味しません。ゲイン、pile-up、背景、CCD の境界、応答などは観測ごとに確認してください。

実行例として、XRISM の Vela X-1 観測（ObsID `300057020`）を用意しています。

## 動作環境・事前準備

実データの解析を始める前に、次を用意してください。

| 項目 | 用意するもの |
| --- | --- |
| Python | Python 3.10 以上と `venv` または `pyenv` などの環境管理手段。`pyenv` 自体は必須ではありません。 |
| HEASoft | 使用する装置の XRISM タスクを含むインストール。実行するシェルで初期化し、`xapipeline` などを呼び出せるようにします。 |
| CALDB | XRISM の Resolve/Xtend 用較正ファイルと CALDB の設定。使用するシェルで `CALDB`、`CALDBCONFIG` などを初期化します。 |
| 観測データ | 既に取得済みなら `xrism/<ObsID>/` の下に `auxil/`、`resolve/`、Xtend 使用時は `xtend/` を用意します。未取得なら HOPPY の `download` コマンドも使えます。 |
| 追加ツール | フィットには PyXspec、QDP 図の PDF/PNG 出力には Ghostscript を用意します。Resolve の NXB 工程では対応するデータベースも必要です。 |

Python パッケージの Astropy、NumPy、SciPy、Matplotlib、PyYAML は、次の `pip install -e .` でインストールされます。HEASoft、CALDB、PyXspec、Ghostscript はこれとは別に準備します。HEASoft/CALDB の初期化方法は各自のインストールに従ってください。macOS で `hea` を定義している場合は、解析の前に `hea` を実行します。

## インストール

```bash
git clone https://github.com/tenoto/hoppy.git
cd hoppy
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
hoppy --version
```

`hoppy --version` でインストールした版を確認してください。以下の設定例は 0.4.0a7 のコードに対応します。`pip install -e .` は編集中のチェックアウトを参照します。

## リポジトリ内のフォルダ

| フォルダ | 内容 |
| --- | --- |
| `src/hoppy/cli/` | `hoppy xrism ...` コマンドの引数と起動処理。 |
| `src/hoppy/config/` | プロジェクト設定と保存先パスの解決。 |
| `src/hoppy/execution/` | コマンド実行、処理記録、HTML 一覧に使う共通処理。 |
| `src/hoppy/missions/xrism/` | XRISM 共通のダウンロード、既存データの登録など。 |
| `src/hoppy/missions/xrism/resolve/` | Resolve の再処理、選別、スペクトル、応答、NXB、フィット。 |
| `src/hoppy/missions/xrism/resolve/analysis/` | 再処理から独立した Fe Kα/Kβ 狭帯域フィット。 |
| `src/hoppy/missions/xrism/xtend/` | Xtend の画像、領域、抽出、応答、品質確認、フィット。 |
| `examples/vela_300057020/` | 外部アーカイブを使う Vela X-1 の設定例と[実行手順](examples/vela_300057020/README.md)。 |
| `examples/xrayproj/` | 以前の XRISM プロジェクトの設定例。 |
| `tests/` | Python の自動テスト。 |
| `validation/xtend/` | Xtend の領域と工程に関する追加の検証コード。 |
| `.github/workflows/` | GitHub Actions のテスト設定。 |

Resolve と Xtend の処理コードは装置別フォルダに配置しています。観測データと解析結果は Git リポジトリの中に置く必要はありません。

## ダウンロード後のパス設定

HOPPY のソース、ダウンロード済みデータ、解析プロジェクトは独立に置けます。まず `examples/vela_300057020/` を作業用のプロジェクトにコピーし、**コピー先の最上位にある `user_config.yaml`** を自分の環境に合わせて編集します。

```bash
project="$HOME/work/test/vela_300057020"
mkdir -p "$project"
cp -R examples/vela_300057020/. "$project/"
```

例えば `$project/user_config.yaml` を次のようにします。

```yaml
schema_version: 1
archive_root: ~/work/research/xray/heasarc
paths:
  archive: archive
  process: process
  analysis: analysis
```

ObsID `300057020` の入力は `~/work/research/xray/heasarc/xrism/300057020/` です。`archive_root` を省略した場合だけプロジェクト内の `archive/` を参照します。`archive_root` は絶対パスまたは `~` で始まるパスを指定してください。`hoppy xrism download --project-root ...` も同じ設定を使います。既存アーカイブを処理するだけなら `download` は実行せず、`register` で管理記録をプロジェクト内に作ります。

`archive_root` には **`xrism/` の親ディレクトリ**を指定します。`paths.process` と `paths.analysis` はプロジェクト内の出力先です。設定を変えたら、登録前に `ls "$HOME/work/research/xray/heasarc/xrism/300057020/resolve/event_uf"` などで入力を確認し、下記の `register --dry-run` を実行してください。解析生成物はプロジェクトの `process/` に書き込みます。

## 観測アーカイブと解析プロジェクト

```text
hoppy/                                 # ライブラリの Git リポジトリ
  src/hoppy/missions/xrism/
    archive.py                          # 両装置で使うダウンロード
    register.py                         # 手元の観測ファイルの登録
    resolve/                            # Resolve 固有コード
    xtend/                              # Xtend 固有コード
~/work/research/xray/heasarc/
  xrism/300057020/                     # auxil, log, resolve, xtend（取得後は変更しない）
  xrism/nxb/v3/                       # ObsID 共通の Resolve NXB データベース
xrayproj/
  user_config.yaml                     # 元アーカイブのパスと保存先
  pipeline_resolve.yaml
  pipeline_xtend.yaml
  records/xrism/300057020/            # 登録 YAML、ダウンロード記録・ロック
  scripts/300057020_reference/          # 観測固有の確認資料
  process/index.html                   # 全 ObsID・装置
  process/xrism/300057020/
    index.html                          # 二つの装置への案内
    resolve/
      workflow.yaml
      index.html                        # Resolve 01–07 / 05b
      01_reprocess_YYMMDDhhmm/
      ...
    xtend/
      workflow.yaml
      index.html                        # Xtend 01–07
      01_reprocess_YYMMDDhhmm/
      ...
  analysis/xrism/300057020/
    resolve/
    xtend/
```

HTML のステータスと項目は英語表記で、各工程に観測天体、観測日、露出時間（ks）を表示します。工程 06 はピクセル ID ごとの全グレードと Hp の計数率図を出力します。番号順の 6×6 表示であり、検出器上の物理配置を意味しません。工程 04 のライトカーブは GTI 内のイベントだけを数え、GTI 外のビンのレートは欠損値です。工程 02 の `rslbratios` 診断図は別の診断レシピによるので、工程 04 のライトカーブとは区別してください。

各処理フォルダには原則として `config.yaml`、`step.yaml`、`results.yaml`、`output/`、`logs/`、`index.html` を置きます。この工程内の `config.yaml` は実行時パラメータの記録で、プロジェクト最上位の `user_config.yaml` とは役割が異なります。再試行は新しい日時のフォルダを作ります。`process/index.html` と ObsID および装置別の `index.html` から履歴と成果物へ移動できます。Resolve の `--reset` は Resolve 側のみを対象とします。

## すでにダウンロード済みの観測

既存の `auxil/`、`resolve/event_uf/`、必要なら `xtend/event_uf/` を持つ観測は、最初にマニフェストを登録します。ファイルは SHA-256 で記録され、登録にはデータサイズに比例する時間がかかります。記録先はプロジェクト内の `records/xrism/<ObsID>/download.yaml` です。既存の登録記録は上書きしません。アーカイブに旧版の `.hoppy/` がある場合、それは読み取り対象から除外し、変更しません。

```bash
hoppy xrism register --project-root "$HOME/work/test/xrayproj" --obsid 300057020 --dry-run
hoppy xrism register --project-root "$HOME/work/test/xrayproj" --obsid 300057020
```

必要なら `hoppy xrism download --project-root ... --obsid 300057020 --scope all --dry-run` と、同じコマンドから `--dry-run` を外したものを使えます。`--scope all` は auxil、log、resolve、xtend の取得を対象にします。工程を実行した際、ObsID のフォルダが無ければ `--execute` が公開データを `archive_root/xrism/<ObsID>/` に取得します。既存のフォルダは自動追記せず、登録記録が無い場合はプロジェクト内の `records/` に登録します。途中までのダウンロードは明示的な `download` コマンドで再開してください。Resolve のゲイン処理には対応する Fe55 の `px5000` イベントと CALDB が必要です。NXB は `archive_root/xrism/nxb/v3/` に一度だけ保存して全 ObsID で共有し、既存ファイルを検証して再利用します。取得時には別の一時ファイルから検証後に配置します。

## Vela X-1 / 300057020 の実行例

[`examples/vela_300057020/`](examples/vela_300057020/) にプロジェクト設定、Resolve/Xtend の設定と観測資料のひな形を置きました。実行方法は [例の README](examples/vela_300057020/README.md) を参照してください。座標は出発点です。別の ObsID の除外領域やゲイン評価をそのまま流用しません。

| Resolve | 主な処理 | Xtend | 主な処理 |
| --- | --- | --- | --- |
| 01 | xapipeline 再処理 | 01 | Xtend 再処理 |
| 02 | rslbratios 診断 | 02 | SKY/DET 画像 |
| 03 | 段階的イベント選別 | 03 | DET 領域候補 |
| 04 | ライトカーブ・PI | 04 | source/background 抽出 |
| 05 | RMF・ARF | 05 | RMF・ARF |
| 05b | Resolve NXB | 06 | QC |
| 06 | ゲイン等の QC | 07 | 背景を使ったフィット |
| 07 | 単純モデルフィット | | |

Xtend 03 の領域は候補であり、窓・CCD ギャップ・bad pixel・他天体・pile-up を確認してから 04 を進めてください。`auto_badimg` は検出器境界をもとに探索用の領域を作ります。Resolve の `05b` では外部 NXB データベースが必要です。Fit のモデルは YAML で変更できます。Vela X-1 の吸収や輝線を単純 power-law モデルだけで論じないでください。

### Resolve Fe Kα の解析

`process/` の Resolve 04、05、05b を使って、独立した `analysis/xrism/<ObsID>/resolve/` に Fe Kα の `powerlaw+zbfeklor`、Fe Kβ の `powerlaw+zbfekblor` 狭帯域フィットを保存できます。設定例は [`fe_ka_fit.yaml`](examples/vela_300057020/fe_ka_fit.yaml) と [`fe_kb_fit.yaml`](examples/vela_300057020/fe_kb_fit.yaml) です。元アーカイブと工程の出力は変更しません。

```bash
export HOPPY_XSPEC_PYTHON="$(command -v python)"  # PyXspec が使用可能な HEASoft Python
hoppy xrism fe-ka-fit --project-root "$project" --config "$project/fe_ka_fit.yaml" --dry-run
hoppy xrism fe-ka-fit --project-root "$project" --config "$project/fe_ka_fit.yaml" --execute
hoppy xrism fe-kb-fit --project-root "$project" --config "$project/fe_kb_fit.yaml" --dry-run
hoppy xrism fe-kb-fit --project-root "$project" --config "$project/fe_kb_fit.yaml" --execute
```

`$project` は上の Vela X-1 設定例をコピーしたディレクトリです。NXB は図に比較表示するだけで、フィットには加減算しません。C-stat を未減算スペクトルに適用します。速度幅と Redshift はそれぞれのフィットで自由パラメータであり、Fe Kα と Fe Kβ の間では結合しません。Fe Kβ は Fe XXVI、背景、ゲインの影響を確認してください。解析履歴は `analysis/xrism/300057020/resolve/index.html` から確認できます。

## テストと制限

```bash
python -m pip install pytest build
python -m pytest -q
python validation/xtend/check_xtend.py
python -m build
```

オフライン試験は API・ファイル配置・履歴・簡単なデータ整合性を対象とし、HEASoft/CALDB による実観測の全工程や科学的な妥当性は保証しません。実データを使うときは dry run、ログ、HTML、必要な CALDB/NXB、作成した図を確認してください。

ライセンスは [MIT](LICENSE) です。詳細な変更点は [RELEASE_NOTES.md](RELEASE_NOTES.md) を参照してください。

## Multi-ObsID Fe K survey (0.4.0a8)

See [`examples/xrism_feka_survey/`](examples/xrism_feka_survey/README.md).
The opt-in `hoppy xrism fe-survey` command runs register, Resolve steps and separate
observed-frame K-alpha/K-beta fits per target; failures are logged per ObsID.
Use `--stages observed_feka observed_fekb` to fit an already processed observation.
Inputs remain under the configured external HEASARC archive. The planned orbital
correction stages are documented but cannot yet be executed. The current narrow-band
fits are exploratory and do not reproduce the full model of the conference slides.
