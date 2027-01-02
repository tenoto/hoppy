# v0.4.0a7 — Resolve Fe Kβ analysis (development release)

- Add `hoppy xrism fe-kb-fit` under `analysis/xrism/<ObsID>/resolve/` with XSPEC `powerlaw+zbfekblor`.
- Share the Fe Kα provenance checks, dual responses, NXB comparison, bounded C-stat fit, plots, and analysis index.
- Add an independent Vela X-1 configuration for the 7.00–7.18 keV band; do not implicitly tie Kβ parameters to Kα.

# v0.4.0a6 — Resolve Fe Kα analysis (development release)

- Add `hoppy xrism fe-ka-fit` as a separate analysis stage under `analysis/xrism/<ObsID>/resolve/`.
- Validate adopted Resolve 04/05/05b outputs against recorded SHA-256 hashes before fitting.
- Fit the gross Hp spectrum with PyXspec `powerlaw+zbfeklor` using core and ELC responses; free velocity width and redshift, C-stat, bounded repeat fits, and NXB displayed without subtraction.
- Write ObsID-bearing results, configuration, logs, provenance, figures, and an analysis index. The observation pipeline and original archive are not modified.

# v0.4.0a5 — アーカイブ共有と表示の改善（開発版）

- 改訂した日本語 README と Vela X-1 の外部アーカイブ設定例を継続。
- 観測フォルダが存在しない場合に取得し、既存の生データは登録・検証して再利用。失敗した転送は明示的な download で再開。
- Resolve NXB データベースを archive_root/xrism/nxb/v3 で ObsID 間共有。
- 工程と一覧 HTML を英語表示にし、天体・観測日・露出を記載。
- Resolve 06 に PIXEL ID 別の計数率図を追加。

# v0.4.0a4 — 装置別の import パスに統一（開発版）

- 旧 `hoppy.missions.xrism.pipeline` などの転送モジュールを削除。Resolve は `hoppy.missions.xrism.resolve`、Xtend は `hoppy.missions.xrism.xtend` の下に実装を統一。
- CLI、テスト、README の参照先を更新。既存の 0.4.0a3 で動いている解析プロジェクトの入力や出力は変更しない。

## 以前の開発版

# v0.4.0a3 — 外部アーカイブの完全分離（開発版）

- プロジェクト直下の見える `user_config.yaml` の `archive_root` で、ダウンロード済み観測をコード・処理ディレクトリの外に置けるようにした。`hoppy xrism download --project-root` も同じ保存先を使う。
- `hoppy xrism register` で、既存 ObsID のファイルサイズと SHA-256 を走査して`records/xrism/<ObsID>/download.yaml` にマニフェストを作成。入力ディレクトリに `.hoppy/` を作らず、元データは移動・上書きしない。
- Resolve と Xtend の実装を `missions/xrism/resolve/` と `missions/xrism/xtend/` に分けた。旧 import と `python -m` の入口には互換用転送モジュールを残した。
- 新しい結果は `process/xrism/<ObsID>/resolve/` と `.../xtend/` に分離し、両方の工程を 01 から採番。装置別 workflow.yaml と HTML、ObsID と全体の HTML を作成する。
- NXB は既存の外部データベースを読み取り専用で利用し、不足時の取得はプロジェクト内 `calibration/` に限定。ダウンロード記録とロックもプロジェクト内に保存。
- `300057020` Vela X-1 の設定例を追加。観測固有の領域と品質は未承認のひな形。
- 既存の 30–36 の出力は移動・削除しない。古い記録と新形式の同時採用や自動移行はサポートしない。
- オフライン自動試験は実施。Mac 上での当該 ObsID の HEASoft/CALDB による実行は未検証。

## 既存版

# v0.3.0a1 — 公開準備メモ

- Resolve 01–07（05b NXB を含む）と Xtend 30–36 を同じ `hoppy` パッケージに統合。
- `hoppy xrism resolve` / `hoppy xrism xtend` の入口を追加。従来の `download` と `reprocess` は維持。
- 共通の workflow HTML に両装置の工程を表示。旧 Xtend 更新バンドルの installer はリポジトリの実行コードに含めない。
- Resolve 側の PyXspec `ignore bad` 呼び出しを AllData API に修正。
- 設定例と観測別 reference の YAML/region を `examples/xrayproj` に分離。生データ・プロセス出力を追跡しない。
- Python パッケージを `0.3.0a1` としてビルド確認。HEASoft/CALDB によるエンドツーエンド実観測試験と他 ObsID への一般化は今後の課題。
- 公開直前に、例の region や観測品質の判断について解析担当者がレビューすること。

## 0.4.0a8

- Added a project-local, opt-in multi-ObsID Fe-line survey runner and YAML/CSV/optional Excel summary.
- New observed-fit output directories begin `01_observed_feka` and `02_observed_fekb`.
- Reserved orbital timing, energy correction, and corrected-fit stages in an example README; no orbital correction is executed.
