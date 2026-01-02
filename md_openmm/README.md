# OpenMM MD 工作流（Linux + CUDA，适用于本项目 WT vs pT 复合物）

你现在本地已经准备好了 `gpu_handoff/`（受体+WT/pT 代表复合物 PDB + 统计表）。本目录提供在 GPU 机器上跑 MD 的脚本。

## 我替你做的默认决策（你要求我决定）
- **每组 2 个代表起始构象**（WT 2 个、pT 2 个）：从 `gpu_handoff/md_inputs/{WT,pT}` 的 top20 里挑，尽量来自不同 start（降低起始偏置）。
- **每个起始构象跑 3 条 replica**（不同随机种子）。
- **每条 replica 生产期 200 ns**（比单条 500ns 更稳、更容易做统计；总量也已经接近 “微秒级” 的量级）。
- **显式溶剂**：TIP3P + 0.15M NaCl。
- **力场**：AMBER ff14SB（通过 AmberTools/tleap 生成拓扑，确保 `TPO` 可参数化）。

> 你有 100G 显存，这个规模非常轻松；瓶颈更多来自总步数/输出频率。

---

## 1) 在 GPU 机器上创建环境（推荐 conda）

```bash
conda create -n md -c conda-forge python=3.11 openmm ambertools pdbfixer mdtraj numpy -y
conda activate md
```

## 2) 将本地文件拷到 GPU 机器

拷两个目录：
- `gpu_handoff/`
- `md_openmm/`

例如（示意）：

```bash
rsync -av gpu_handoff md_openmm user@gpu-host:/path/to/workdir/
```

## 3) 一键批量跑（WT vs pT）

在 GPU 机器上：

```bash
cd /path/to/workdir
python md_openmm/run_batch.py \
  --handoff_dir gpu_handoff \
  --out_dir md_runs \
  --n_complexes_per_group 2 \
  --replicas 3 \
  --prod_ns 200 \
  --temperature 300 \
  --friction 1.0 \
  --timestep_fs 4 \
  --report_interval_ps 100 \
  --checkpoint_interval_ps 1000
```

输出：
- `md_runs/WT/...` 和 `md_runs/pT/...`：每个复合物每条 replica 一个子目录
- 每条 replica 会生成：
  - `minimized.pdb`
  - `equilibrated.pdb`
  - `traj.dcd`
  - `state.xml`（最终状态）
  - `log.csv`（能量/温度/密度）
  - `checkpoint.chk`

## 4) 先跑通再加量（建议）
如果你想先验证一切 OK，再上长跑：

```bash
python md_openmm/run_batch.py --handoff_dir gpu_handoff --out_dir md_test --n_complexes_per_group 1 --replicas 1 --prod_ns 5
```

---

## 结果怎么回答你的科学问题（简版）
- **“磷酸化是否更容易结合/更稳定？”**
  - 对比 WT vs pT 在 MD 中的：
    - 复合物 RMSD（肽段相对受体）
    - 接触数（肽-受体 4Å 内原子对/残基对）
    - pT 位点周围盐桥/氢键占有率
    - 体系是否频繁解离（接触数掉到接近 0）

我后续可以继续补 `analyze_md.py` 来自动输出这些指标（你跑完给我目录即可）。


