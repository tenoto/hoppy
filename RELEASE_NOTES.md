# v0.3.0a1 — 公開準備メモ

- Resolve 01–07（05b NXB を含む）と Xtend 30–36 を同じ `hoppy` パッケージに統合。
- `hoppy xrism resolve` / `hoppy xrism xtend` の入口を追加。従来の `download` と `reprocess` は維持。
- 共通の workflow HTML に両装置の工程を表示。旧 Xtend 更新バンドルの installer はリポジトリの実行コードに含めない。
- Resolve 側の PyXspec `ignore bad` 呼び出しを AllData API に修正。
- 設定例と観測別 reference の YAML/region を `examples/xrayproj` に分離。生データ・プロセス出力を追跡しない。
- Python パッケージを `0.3.0a1` としてビルド確認。HEASoft/CALDB によるエンドツーエンド実観測試験と他 ObsID への一般化は今後の課題。
- 公開直前に、例の region や観測品質の判断について解析担当者がレビューすること。
