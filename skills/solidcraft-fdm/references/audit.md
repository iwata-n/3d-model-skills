# fdm-audit 01〜12

[監査CLI](../scripts/audit.py) はプレート単位で同時出力の整合性を調べ、指定項目の候補、集計値、欠測理由を `audit.json` に記録する。スキルのルートから実行。番号列を引用符で囲み、`--out` に未作成のディレクトリを指定する。

```sh
python -X utf8 -B scripts/audit.py --project job.3mf --plate 1 --result slice-run/result.json --gcode slice-run/plate_1.gcode --spec conditions.json --checks "01,02,03,04,08,09,10,11,12" --out run-p1
python -X utf8 -B scripts/audit.py --plate 1 --spec measured.json --checks "05,06,07" --out measured-p1
```

## 入力と判定

- [合成条件](../examples/conditions.json) は書式例。項目ごとに実データ、要求と出典を設定。`context` に版、材料、向き、試験条件、測定器と誤差を残す。未測定値は省略または `null`。[欠測例](../examples/incomplete.json) を参照。仮定の装着情報や計算例の数値を実績へ転記しない。
- `--checks` 省略時は01・03・04。05〜07だけなら条件JSONとプレート番号で実行可。04は結果JSONだけでも一部集計可能だが経路は未検査。複数プレートは [集計CLI](../scripts/slice_report.py) の `--expect-plates` で一式を突合し、各プレートで実行。
- 層・材料IDは1始まり、工具IDは0始まり。`label` は3MF内の `identify_id`。01の `data.labels` で部品名と照合。`row` はG-code行。XY・Zは対象プレートの造形台座標mm。矩形 `box` は `[xmin,ymin,xmax,ymax]`。03・10の `layers` は両端を含む範囲、08は層番号の列挙。
- 終了0には `checked`（条件内で指摘なし）、`measured`（集計のみ）、`not_applicable`（対象外）がある。1は `review`（要確認）。2は `unknown`（未完了）または実行失敗。未完了を優先。`checks` の各番号で `status`、`data`、`findings`、`missing` を確認。`count: null` をゼロ扱いしない。既知の指摘と未検査範囲を併記。出力自体がない場合は標準エラーと入力条件を確認。
- レポートと追試用の条件、入力SHA-256、Studio版・プロファイル・警告、目視範囲を保存。ラベル・層・XYZ・禁止矩形・交差件数・根拠と対応を記録。入力同士の整合だけでは同時出力を証明できない。

## 装着、経路と多色

**01 機種と配置**　`hardware` の `printer_model`、`bed`、`loaded` の材料ごとのIDと色、`tools` の径 `diameter` と給材可能な `materials` を現物から設定。個別制約は `area` にXY頂点列、`height` に上限を設定。必要に応じ `ams_lite` を明示。装着が不明なら省略して未確認とする。線幅を含む押出領域を造形範囲・除外域・高さに照合。ヘッド移動や手動交換の可否は別途確認。

**02 初層の隙間**　3MFの平らな接地面から幅付きの押出軌跡を引き、既定で0.05 mm²以上の領域を第4層まで追跡。`min_area_mm2` と `layers` で変更可。部品のない層まで指定しない。単独実行は [初層CLI](../scripts/first_layer.py) を使う。

```sh
python -X utf8 -B scripts/first_layer.py job.3mf --plate 1 --gcode slice-run/plate_1.gcode --fail-on-gaps --out gaps-p1
```

`--fail-on-gaps` で候補があれば終了1。未完了は2。`summary.json`、`gaps.csv`、部品別PNGを照合。`x_mm,y_mm` は外面から見た部品左下基準、`plate_x_mm,plate_y_mm` は造形台基準。`remaining_mm2` は各層まで共通して残る隙間。裏から埋まっても表面の品質は未確認。`--baseline old.gcode` は同じ接地面・配置・ラベルを確認した場合のみ。単独CLIではジョブ全体の照合は行わない。

**03 無支持区間**　直下層の部品・支持の押出帯に対し、橋・壁・線の開始部などの中心線が外れる長さを抽出。両端支持、片持ち、両端なしを分ける。`max_span_mm` は同条件の試験で得た両端支持の許容長。台側の意匠は `no_bridge` に初層から裏打ち開始層までの矩形と層、必要ならラベルを指定。橋・内部橋・支持・無支持区間の交差を確認。条件なしなら分布のみ。部分接触、曲線、実際の垂れを画面・実物で確かめる。

**04 材料切替と見積もり**　最初の選択を除き、実際にXY押出を伴う順で材料遷移 `material_changes`、工具交替 `tool_changes`、工具ごとの材料交換 `same_nozzle_changes` を分離。Studio交換欄の比較対象は最後の値。`required_materials` で必須材料、`require_tower` で切替後の塔経由を指定。`runs` で部品開始点と順序を確認。総量から支持込みのmainを引いた差、塔の指令推定（正味E長×材料断面積×密度÷1000、mmとg/cm³）、排出注釈数、回収質量は別指標。

**08 色別の経路**　部品別の配列で `label`、`materials`、`layers` を指定。層中央断面と同色の中心線・被覆率・分断を照合。`min_fraction` は最低被覆率、`continuous` は連続性の要求。文字の抜きは `openings` に空けるXY多角形の配列を設定。境界上だけの経路、細線、分断、閉塞はフィラメント表示で確認。

**09 中実厚**　部品ごとの配列に `label`、測点 `xy`、基準 `surface_z`、測定方向 `direction`（`up` または `down`）、必要厚 `min_mm` を指定。壁と中実線が途切れずに覆うZ長さを照合。疎充填・橋を区別。測点近傍と最薄断面を目視確認。

**10 支持と継ぎ目**　`avoid` に摺動面・嵌合面・外観面の禁止矩形を指定。未指定は抽出のみ。支持と界面の押出帯、外周の開始点を照合。支持と部品の対応、継ぎ目の実位置、除去方向と工具の余地を目視確認。

**11 体積速度と冷却**　正味E長×材料断面積×送り速度F÷60÷経路長からmm³/sを推定し材料上限と比較。減速設定が有効なら `layer_seconds` に各層のStudio時間を秒で入力。総時間から補間しない。短い線での加減速、丸め、小突起の変形は別途確認。

## 実物測定と欠測

**05 嵌合**　`hole_mm` と `shaft_mm` に最小・最大径の組、`hole_error_mm` と `shaft_error_mm` に各測定誤差を指定。直径差の両端を誤差の和だけ広げ `required_mm` と比較。境界をまたぐ場合は再測定。`round_coaxial` が真なら片側値も算出。挿入力、保持、通りは実試験で補う。

**06 荷重**　方向・荷重N・回数・亀裂・永久変形mmを試験要求と突合。要求荷重・回数に未達なら未完了。亀裂や変形超過の既知情報も残す。支点、荷重方向の一致、保持時間は記録から人が確認。

**07 反り**　冷却後の浮き `lift_mm` を `positions` と同順で指定し `max_lift_mm` と比較。既定は左前・右前・右奥・左奥。別計画では `required_positions` も明示。位置の重複・欠測があっても既知の超過は記録。接地、乾燥、冷却条件を分けて確認。

**12 回収廃材**　同じ工具内の交換を方向別に数える。該当交換なしは対象外。`same_material` と `comparable` を確認し、変更前後の塔、排出、支持、ブリム、不合格品、その他を重複なく秤量。時間と質量を合格数で割り、色移りや強度も含めて比較。未回収分を0としない。不合格・合格数0・欠測・誤差和以内・増加時は `saved_g_per_good` を採用しない。`reference_difference_g_per_good` は参考差。

## 制約と再検証

対象はBambu Studio `02.09.02.65` の注釈付き外部G-code、層順、同径、mm、平坦な接地面を持つ通常パーツ。3MFは展開後512 MiB以内。移動はG0/G1、円弧はXY面のI/J形式。ラフト、動的割当、混径、ペイント、負形状、独自マクロ、注釈欠落などは手動照合が必要。未対応の影響範囲を明記する。

異なる版・版不明なら経路依存項目は未完了。ヘッダーを書き換えて判定を通さない。対応版を増やす際は単独・全プレート、単一工具と独立工具、引戻し・復帰、交換欄、層高・幅・色・質量、異常入力を実際の同時出力で照合。[対応版の集合](../scripts/slice_report.py) とテストを一緒に更新。
