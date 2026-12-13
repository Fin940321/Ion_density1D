# 第五階段整理紀錄

> 歷史整理紀錄：下文保留當時的路徑、Git 狀態與待辦。2026-11-12 的最新決策見文末「決策同步」與 [目前使用說明](../README.md)。

## 範圍

- 原專案由 `New_Analysis/Others/Ion_density1D/` 搬至 `New_Analysis/Code/Ion_density1D/`。
- 原 `.git` 與 `.gitignore` 保留，不還原既有工作區變更，不建立提交。
- 舊版 Python 程式移入 `expired/code/`，notebook 移入 `expired/notebooks/`，圖片移入 `pic/`。
- 原根目錄的 PDB 與 DCD 成對移入 `tab/legacy_root/`；原 OTf run 保留整個子目錄及檔名，移入 `tab/`。
- `Code/ion_density1D_V5.py.py` 移入 `code/ion_density1D_V5.py`；內容與整理前專案 HEAD 的 `ion_density1D_V5.py` 完全相同。
- 原有程式、資料及 notebook 內容均不因分類而修改。舊程式仍依目前工作目錄找資料，使用方式記錄於 README。

逐檔來源與去向列於 `file_map.tsv`，其中路徑以原 `New_Analysis/` 及新專案根目錄為基準。

## 驗證方法

搬移前建立 SHA-256 與檔案屬性清單，搬移後依對照核對；Git 的 HEAD、分支、遠端及內部檔案另行核對。由於檔案被分類到新路徑，工作區的 Git status 預期會改變。

V5 使用 `Result/BMIM_TFSI_2CNTG_100ns_CV_Done/1V/` 的結構與軌跡，在暫存目錄擷取索引 5000–5003 的四個影格作為小型執行驗證。V5 自身仍取該四影格的後半段，整理前後使用同一份輸入比較五個數據表與圖片。原始軌跡及既有研究結果不被覆寫。

此檢查僅驗證搬移沒有改變程式輸出，不代表四個影格足以支持正式物理解釋，也不代表其他歷史版本均已重跑。

驗證結果：整理前後的五個 1000×2 數據表及一張 PNG 逐位元組相同，數據皆為有限值；沒有新增警告。原程式產生的 z 中心點為 float32，輸出再保留六位小數，因此相鄰 bin 間距約為 0.260406–0.260437 Å。檢查確認輸出座標符合原計算精度與格式，且搬移前後相同；本次未改變數值精度。

## 既有問題與限制

- 原專案工作區的 `ion_density1D_V5.py` 在整理前已顯示刪除；此次使用內容相同的 `Code/` 現存副本建立新的程式位置，沒有執行 Git 還原。
- OTf 歷史資料不能直接套用 V5 的 TFSI 原子選取；未補造缺少的結構或力場輸入。
- `CM_density_profile_seaborn.ipynb` 所需的 `for_openmm.pdb` 未包含在原專案。
- 原 OTf run 名稱含 2 V，但其中一個 PDB 檔名含 3 V；保留原名，未推定它們屬於相同條件。
- 測試讀取既有 PDB 時，MDAnalysis 提示部分原子的元素欄位未知；DCDReader 也提示未來版本將改變 timestep 行為。本次不修改原始 PDB 或演算法來消除既有提示。
- 目前程式仍有固定 1 V 圖題及輸出檔名，未新增多電壓設定介面。

## 2026-10-29 外層整理更新

目前路徑為 `/home/atuo/Academic_Workspace/Research/Code/Ion_density1D/`。先前紀錄中的來源路徑保留作歷史對照。README 的目前執行範例已更新；共通手動事項見工作區根目錄 MANUAL_ADJUSTMENTS.md。

## 2026-11-12 決策同步

研究範圍維持目前 1–4V，5V、6V 不補資料也不擴充疊圖；既有取樣保留。

此次只更新 Markdown，沒有修改程式、原始資料、圖片或 Git 提交；其餘待辦以工作區 MANUAL_ADJUSTMENTS.md 為準。
