# 3Dモデル用スキル

FDM部品の設計レビューと造形検査を支援する、日本語のエージェントスキル。各フォルダーに手順・Python CLI・合成テストを収録。必要な方だけ導入できる。

- [solidcraft-fdm](skills/solidcraft-fdm/SKILL.md) はSolidCraftでの設計・改修から、可動検査、Blender連携、操作式レビュー、Bambu Studioの積層・多色・廃材・実測の照合までを扱う。薄壁CLIも同梱。
- [wallcheck](skills/wallcheck/SKILL.md) はSTL・3MFの水平断面から薄壁候補を探す。CADやスライサーを起動せず、位置と最小幅をJSON・HTMLに出力。
- [fdm-lid-art-direction](skills/fdm-lid-art-direction/SKILL.md) は多色FDMケース天板（70 × 93 mm・5〜6色フラットPLAなど）の意匠設計とイメージ案作成を扱う。デザイン哲学・洗練された暗示・Style DNA固定・反クリップアート批評を経て実寸比較ボードを作り、承認後の厳密ベクター化・CAD工程へつなぐ（純Markdown手順のみ、Python依存なし）。
- [color-lithophane](skills/color-lithophane/SKILL.md) は画像からバックライト用カラーリトファンの色別パーツ入り3MFを生成する。透過色の予測、全層の隙間・重なり検査、G-codeからの色抜け確認、校正板と測色値からのパレット作成に対応。

## 導入

GitとPython 3.11以上を用意（`fdm-lid-art-direction` のみ導入する場合はPython依存の導入・テストは不要）。以下はPowerShellで対象プロジェクトのルートから実行。`$name` は必要なスキル名に変更。取得先、仮想環境、導入先に未使用の名前を使う。依存関係とスクリプトを確認してから実行する。

```powershell
$name = 'solidcraft-fdm'
$source = '../3d-model-skills'
git clone --depth 1 https://github.com/iwata-n/3d-model-skills.git $source
if ($LASTEXITCODE -ne 0) { throw '取得失敗' }
$dest = ".agents/skills/$name"
if (Test-Path -LiteralPath $dest) { throw '同名スキルあり。更新手順を確認' }
New-Item -ItemType Directory -Force -Path .agents/skills | Out-Null
Copy-Item -LiteralPath "$source/skills/$name" -Destination $dest -Recurse -ErrorAction Stop
python -m venv .venv-fdm
$py = '.venv-fdm/Scripts/python.exe'
& $py -m pip install -r "$dest/requirements.txt"
& $py -m pip check
& $py -X utf8 -B -m unittest discover -s "$dest/tests"
```

両方使う場合は同じ取得先・仮想環境で、もう一方のフォルダーもコピーして依存導入とテストを繰り返す。macOS・Linuxでは選んだフォルダーを同じ配置へコピーし、仮想環境の `bin/python` を使う。利用するクライアントのスキル配置規約に従い、セッションを再読み込み。仮想環境のPythonを使うよう指定する。

**更新**　取得先で `git pull --ff-only` を実行。変更点を確認し、旧スキルを検索対象外へ退避。更新後のフォルダーを同じ場所へ丸ごとコピーし、依存導入・`pip check`・テスト・再読み込みを再実行。ローカルの編集は差分を確認して反映。再現性が必要なら `git rev-parse HEAD` と依存の版を記録する。

## 使い方

- `$fdm-lid-art-direction 16 mmダメカンケースの天板で、キャラ非描写のオマージュ案を6色フラットPLA前提で4案作成し、実寸比較ボードを提示。`
- `$solidcraft-fdm 箱の蓋を改修。収納物を入れたまま開閉と抜き差しを確認し、維持する本体との差分、薄壁、操作式プレビューを提示。`
- `$wallcheck 造形姿勢のSTL全品をノズル径0.4 mmで検査。最薄位置と未検査範囲を報告。`
- `$color-lithophane この風景写真を幅144 mm、P3C・5色でモデル化。予測画像と検査結果を提示。`

新規案ではイメージ図の承認後にモデリング。全品のCAD・薄壁検査を経て、操作式プレビューで原本の版を承認後に造形用3MFを準備。寸法照会、既存ファイルの検査、実測の集計はその段階から始める。

## 合成データで試す

上記のPowerShell変数を使用。出力先は初回実行用。各例は独立し、実機・CAD・ネットワーク不要。生成される入力はパーサー検査用。実機へ送信せず、値を推奨設定や測定結果に流用しない。

### solidcraft-fdm

```powershell
& $py -B "$dest/scripts/sample_plate.py" demo
& $py -X utf8 -B "$dest/scripts/slice_report.py" demo/result.json --expect-plates 1
& $py -X utf8 -B "$dest/scripts/audit.py" --plate 1 --project demo/sample.3mf --gcode demo/paths.txt --result demo/result.json --spec "$dest/examples/conditions.json" --checks "01,02,03,04,05,06,07,08,09,10,11,12" --out demo/review
$LASTEXITCODE
& $py -X utf8 -B "$dest/scripts/audit.py" --plate 1 --spec "$dest/examples/incomplete.json" --checks "05,06,07" --out demo/partial
$LASTEXITCODE
```

[2層の合成部品](skills/solidcraft-fdm/scripts/sample_plate.py) には初層の隙間と橋がある。[全項目の例](skills/solidcraft-fdm/examples/conditions.json) は終了1。`demo/review/audit.json` の02に隙間1件、03に最長5 mmの両端支持区間を記録。12は同一工具内の交換がなく対象外。[欠測例](skills/solidcraft-fdm/examples/incomplete.json) は終了2。`demo/partial/audit.json` の05〜07は `unknown`、件数 `null`。亀裂と反り超過の指摘は残る。

### wallcheck

```powershell
& $py -B "$dest/scripts/sample_walls.py" bars
& $py -X utf8 -B "$dest/scripts/wallcheck.py" bars --nozzle 0.4 --json walls.json --html walls.html
$LASTEXITCODE
```

[合成直方体](skills/wallcheck/scripts/sample_walls.py) 2点のうち厚さ0.25 mmに1件、1.00 mmに0件。終了1。`walls.html` の測定線と `walls.json` の座標を照合する。

## 対応環境と限界

- CLI検証環境はWindows、Python 3.11。ほかのOS・Python版は未検証。依存は [wallcheck](skills/wallcheck/requirements.txt) がNumPyとShapely、[solidcraft-fdm](skills/solidcraft-fdm/requirements.txt) はさらにPillow、[color-lithophane](skills/color-lithophane/requirements.txt) はNumPy・Pillow・manifold3d。color-lithophaneの検証環境はLinux、Python 3.13、Bambu Studio 02.09.02.65。同梱パレットは未校正で、実機造形は未確認。初層PNGに日本語を表示する場合は環境変数 `FDM_FONT` に利用可能なフォントファイルを指定。
- [設計・差分・可動](skills/solidcraft-fdm/references/design.md) にはSolidCraft本体と専用MCPが必要。[Blender連携と操作式プレビュー](skills/solidcraft-fdm/references/preview.md) は利用する工程に応じてBlenderや3Dビューアーを用意。製品本体・MCPサーバー・フォントは含まない。
- [造形用3MFと積層](skills/solidcraft-fdm/references/printing.md) の作成・確認にはBambu Studioが必要。[fdm-audit 01〜12](skills/solidcraft-fdm/references/audit.md) の経路解析は `02.09.02.65` の注釈付き出力、同径、層順、通常パーツを対象とする。版不明・未対応・欠測を合格扱いしない。
- CLIはローカル解析専用。外部サービスへのモデル登録、プリンター通信、造形操作は行わない。信頼できる入力を使い、検査結果を共有する前にファイル名・注釈・条件欄を確認。CAD、経路推定、見積もり、実物測定は別々に記録。合成テストだけでは実機の嵌合・強度・成形品質は確認できない。
