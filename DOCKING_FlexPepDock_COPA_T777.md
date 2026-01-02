本文件把“你现在缺什么文件、如何获得、怎么跑 WT vs pT 对比”写成可执行流程（基于你现有目录）。

## 你现在缺什么（最小可跑集合）

你已经有：
- **肽段 PDB（WT 与 pT/TPO）**：`docking_inputs/copa/peptides_pdb/*.pdb`
- **DHHC12 全长 AlphaFold PDB**：`dhhc12/structure/AF-Q8VC90-F1-model_v6.pdb`
- **膜拓扑/TM 注释**：`membrane/TMRs.gff3`

还缺（会导致 FlexPepDock “无从开始”）：
- **受体 PDB（用于对接的 cytosolic 受体）**  
  你目前只有 FASTA：`docking_inputs/dhhc12/ZDHHC12_cyto_concat.fasta`，但 FlexPepDock 必须输入 *PDB*。
- **起始复合物 PDB（受体+肽段在同一个 PDB 里）**  
  FlexPepDock 的 `-pep_refine` 是“精修”，需要肽段起始在受体附近（通常 20~30 Å 以内）。
- **一套固定的运行参数 + score 汇总方式**（确保 WT vs pT 可对比）

## 0) 前置：确认 Rosetta 路径（你机器上已存在）

你之前终端显示 Rosetta 在 `~/Library/Rosetta/main`。下面默认：
- `ROSETTA3=/Users/cafi/Library/Rosetta/main`
- FlexPepDock 二进制：`$ROSETTA3/source/bin/FlexPepDocking.macosclangrelease`
- 数据库：`$ROSETTA3/database`

（你这套 Rosetta 数据库里已自带 `TPO.params`，因此一般不需要额外 `-extra_res_fa`。）

## 1) 生成 DHHC12 cytosolic 受体 PDB（缺的第 1 个关键文件）

运行（在你的 repo 根目录）：

```bash
python3 scripts/build_dhhc12_cyto_receptor_pdb.py \
  --af_pdb dhhc12/structure/AF-Q8VC90-F1-model_v6.pdb \
  --tmrs_gff3 membrane/TMRs.gff3 \
  --include_label inside \
  --out_pdb docking_inputs/dhhc12/ZDHHC12_cyto_segments_from_AF.pdb \
  --out_map_tsv docking_inputs/dhhc12/ZDHHC12_cyto_segments_map.tsv
```

输出：
- `docking_inputs/dhhc12/ZDHHC12_cyto_segments_from_AF.pdb`（受体，多链 A/B/C…）
- `docking_inputs/dhhc12/ZDHHC12_cyto_segments_map.tsv`（新编号到原编号映射）

## 2) 生成起始复合物 PDB（缺的第 2 个关键文件）

以 21mer 为例，分别对 WT 与 pT 生成 20 个随机起始复合物：

```bash
python3 scripts/make_starting_complexes.py \
  --receptor_pdb docking_inputs/dhhc12/ZDHHC12_cyto_segments_from_AF.pdb \
  --peptide_pdb docking_inputs/copa/peptides_pdb/COPA_MOUSE_T777_WT_pep21_767-787.pdb \
  --out_dir docking_runs/starting_complexes/WT_pep21 \
  --n 20 --radius 25 --seed 777 --peptide_chain_id X

python3 scripts/make_starting_complexes.py \
  --receptor_pdb docking_inputs/dhhc12/ZDHHC12_cyto_segments_from_AF.pdb \
  --peptide_pdb docking_inputs/copa/peptides_pdb/COPA_MOUSE_T777_pT777_pep21_767-787.pdb \
  --out_dir docking_runs/starting_complexes/pT_pep21 \
  --n 20 --radius 25 --seed 777 --peptide_chain_id X
```

你会得到：
- `docking_runs/starting_complexes/WT_pep21/*.pdb`
- `docking_runs/starting_complexes/pT_pep21/*.pdb`

## 3) 跑 FlexPepDock（WT 与 pT 必须用同样参数）

### 3.1 先（可选但推荐）对每个起始复合物做 prepack
FlexPepDock 支持 `-flexpep_prepack`：会把侧链预打包后退出，减少偏差。

这里我给你“直接 refine 的最小版”，你先跑通主流程；如果你想，我再把 prepack 也纳入批处理脚本。

### 3.2 批量 refine（建议先 nstruct=50 小规模验证）

WT：

```bash
python3 scripts/run_flexpepdock_batch.py \
  --flexpepdock_bin /Users/cafi/Library/Rosetta/main/source/bin/FlexPepDocking.macosclangrelease \
  --rosetta_db /Users/cafi/Library/Rosetta/main/database \
  --start_dir docking_runs/starting_complexes/WT_pep21 \
  --out_dir docking_runs/flexpepdock_decoys/WT_pep21 \
  --score_dir docking_runs/scorefiles/WT_pep21 \
  --nstruct 50 \
  --peptide_chain X
```

pT：

```bash
python3 scripts/run_flexpepdock_batch.py \
  --flexpepdock_bin /Users/cafi/Library/Rosetta/main/source/bin/FlexPepDocking.macosclangrelease \
  --rosetta_db /Users/cafi/Library/Rosetta/main/database \
  --start_dir docking_runs/starting_complexes/pT_pep21 \
  --out_dir docking_runs/flexpepdock_decoys/pT_pep21 \
  --score_dir docking_runs/scorefiles/pT_pep21 \
  --nstruct 50 \
  --peptide_chain X
```

结果：
- decoys：`docking_runs/flexpepdock_decoys/**/`
- scorefiles：`docking_runs/scorefiles/**.sc`

## 4) 汇总并比较 WT vs pT（“是否促进对接”的最直接证据）

把 WT/pT 的 `.sc` 放在同一个目录最方便（或用软链接）。最简单做法是把两边 scorefile 复制到同一目录：

```bash
mkdir -p docking_runs/scorefiles/pep21_all
cp docking_runs/scorefiles/WT_pep21/*.sc docking_runs/scorefiles/pep21_all/
cp docking_runs/scorefiles/pT_pep21/*.sc docking_runs/scorefiles/pep21_all/
```

然后汇总：

```bash
python3 scripts/summarize_flexpepdock_scores.py \
  --score_dir docking_runs/scorefiles/pep21_all \
  --out_tsv docking_runs/score_summary_pep21.tsv \
  --topk 50 \
  --group_rule "pT777: pT777, WT: _WT_"
```

你重点关注：
- `I_sc`（界面能量，越负越好）
- `total_score`（总体能量，辅助参考）

如果 pT 组在 topK 的 `I_sc` 中位数明显更低、而且更“收敛”（同一模式重复出现），就可以说**磷酸化更促进结合/更稳定**（在该受体模型与采样条件下）。

## 常见坑（你现在最可能遇到的）
- **起始复合物离得太远**：refine 采样不到界面 → 全部 I_sc 接近 0 或很差。调小 `--radius`（比如 15~20）。
- **链 ID 没对上**：记得 `--peptide_chain_id X` 与 `--peptide_chain X` 一致。
- **受体是多链但没告诉 Rosetta**：如果受体是 A/B/C 这种多链（我们这里就是），FlexPepDock 默认可能只把第 1 条链当受体，导致 FoldTree 崩溃。`scripts/run_flexpepdock_batch.py` 现在会自动把“除肽链以外所有链”作为 `-flexPepDocking:receptor_chain`；你也可以手动传 `--receptor_chain ABC`。
- **受体模型不合理**：我们用的是“inside segments 多链拼接”，这是一个“工作假设”。如果你知道真正结合位点在某个 loop/片段上，可以只保留那一段（减少自由度与噪音）。

## 你只需要回答我 2 个问题（我就能把参数再收紧一档）
1) 你更想对接 **pep15/pep21/pep31** 哪个先做主结果？（建议先 pep21）
2) 你对 DHHC12 的潜在结合区域有没有任何先验（比如靠近 DHHC motif、富 Lys/Arg、某段实验提示）？


