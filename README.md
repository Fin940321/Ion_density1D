# 單一電壓離子密度分析

目前維護的程式是 `code/ion_density1D_V5.py`，用於 BMIM/TFSI 系統中五組選定原子的 z 向數密度分析。它由原本 `Research/Code/ion_density1D_V5.py.py` 移入，只修正重複副檔名，未改變分析內容。

## 目錄

| 位置 | 用途 |
| --- | --- |
| `code/` | 目前維護的 V5 程式 |
| `expired/code/` | 舊版腳本，保留原始內容 |
| `expired/notebooks/` | 歷史 notebook，保留原始儲存輸出 |
| `pic/` | 原專案已有的歷史圖片，不能視為本次重新驗證的 V5 結果 |
| `report/` | 整理紀錄、檔案對照與驗證範圍 |
| `tab/legacy_root/` | 原專案根目錄的 PDB 與 DCD，成對保留 |
| `tab/2V_otf_bmim_2cnt_100ns_240411/` | 原有 OTf run 整組資料及附帶程式 |

## 執行 V5

需要 Python、MDAnalysis、NumPy、Matplotlib 與 tqdm。現有工作區可使用根目錄的 Pixi 環境；此專案尚未附獨立的鎖定環境。

程式從**目前工作目錄**讀取以下三個檔案，並將結果寫到同一目錄：

- `start_drudes.pdb`：與軌跡對應的結構。
- `FV_NVT.dcd`：軌跡。
- `start_nodrudes.pdb`：用於辨識 `resname grpc` 電極邊界的結構。

先在另備的分析執行目錄準備對應輸入，再使用已安裝上述套件的 Python 執行：

```bash
cd /path/to/analysis_run
python /path/to/Ion_density1D/code/ion_density1D_V5.py
```

輸出為五個 `density_*.dat` 與 `density_profile_1D_1V.png`。程式會覆寫執行目錄內同名輸出；請不要在需要保留既有結果的目錄直接重跑。

V5 目前使用後半段影格、1000 個 z bins，並依程式中的原子選取條件計算數密度，單位為 atoms/Å³。圖題及圖片檔名仍固定標示 1 V，其他電壓須先檢查標籤；本次整理沒有修改選取條件、取樣方式或正規化。

## 歷史資料與執行目錄

原有資料包含 OTf 系統，不能直接當作 V5 的 TFSI 範例。`tab/legacy_root/` 沒有附上 V5 所需的 `start_nodrudes.pdb`，也未在本次重新確認其系統及電壓歸屬。

舊版腳本中的相對檔名維持不變。若要重跑原本根目錄的分析，應從 `tab/legacy_root/` 執行相應的 `expired/code/` 腳本；歷史 notebook 則須先將 kernel 工作目錄設為對應的資料目錄。`CM_density_profile_seaborn.ipynb` 另需 `for_openmm.pdb`，原專案未附此檔。

Git 歷史及遠端設定已保留。既有 `.gitignore` 仍排除 DCD、log、PNG 及 DAT，因此本機的完整歷史資料不等於 GitHub 會發布的內容；圖片與範例數據尚待逐項選定，這次沒有 commit 或 push。

整理對照見 [report/file_map.tsv](report/file_map.tsv)，驗證與限制見 [report/organization.md](report/organization.md)。

## 目前研究範圍

研究者已確認維持現有 1–4V 的離子密度資料與疊圖，不補 5V、6V，也不擴充目前疊圖。既有後半段取樣策略保留。
