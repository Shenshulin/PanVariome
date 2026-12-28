# CHANGELOG

## [0.17.0a1] - 2026-12-01 — FigureView 画布尺寸自定义（尺寸 / 预览 / 导出三段分离）

`FigureView` 以前只能「塞进卡片」：画布尺寸由绘图模块定死，屏幕缩放和导出尺寸
绑在一起，大图必然被压扁。这次把**画布物理尺寸**、**屏幕预览比例**、**导出 DPI**
拆成三个互不影响的维度，并给所有用 `FigureView` 的图加了常显的画布设置条。

- **纯逻辑层** `gui/canvas_size.py`：`CanvasSpec`（内部恒英寸）、cm/inch 换算、
  4 个预设（A4 横/纵、宽屏 16:9、大型组合图）、`auto_size(fig)`（按子图数量估，
  跳过色标轴）、`resize_width/height`（宽高比锁定，触边界时反推保持比例）。
  范围 2–40 英寸，非法值一律 `ValueError`。
- **内核** `FigureView`：`apply_canvas_size()` 走 `Figure.set_size_inches()`；
  `set_zoom_mode("fit"|"actual")` 只改预览 dpi 与控件像素。关键修复是把
  `FigureCanvasQT.resizeEvent` 的「像素÷dpi→inches」反算去掉（自定义
  `_SizeOwnedCanvas`）——那是画布尺寸漂移 0.4% 的根因，现在窗口缩放、切模式、
  改 dpi 都不会动 inches。1:1 且超出视口时不再把控件撑到画布高度，滚动条才能
  长在内层滚动区里（横纵双向）。Figure / Canvas / Host / ScrollArea 统一纯白。
- **设置条** `gui/canvas_settings.py`：单行 24px，含
  当前尺寸 / 自动适应 / 4 预设 / 自定义尺寸、宽高输入、cm↔inch、宽高比锁定、
  自动 / 适应窗口 / 实际大小三个按钮，右侧尺寸铭牌
  `画布：W × H | 预览：xx% | 导出：300 DPI`。五个动作语义严格分开：自动适应 =
  `auto_size()` 并进 Actual；适应窗口 = 只改预览；实际大小 = 只切模式；
  预设 / 自定义 = 直接指定物理尺寸并进 Actual。
- **输入健壮性**：`keyboardTracking(False)` + `editingFinished`，不逐字符重绘；
  空串/非数字给红字提示且不落盘；越界值夹到边界并明说
  「已修正为 X cm」（QDoubleSpinBox 会静默夹值，所以读的是用户敲的原文而不是 `value()`）。
- **偏好记忆**：QSettings 存 `canvas/unit|preset|width_in|height_in|aspect_locked`，
  坏值逐项降级。**只记偏好不套用**：新图仍用绘图模块自己的尺寸（下拉显示
  「当前尺寸」），记忆值只在用户选「自定义尺寸」时才取用。测试用临时 ini 注入，
  不碰本机注册表。
- **导出**：新增「存 PDF」（`FORMATS` 里本来就有 `.pdf`，复用 `save_figure`）。
  四个按钮收进 `_export_buttons` 统一启停。`save_figure(..., close=False)` 修掉
  「保存后当前图被 `plt.close` 掉」的隐患；`gui/export.py` 的批量导出同样改成
  `close=False`（那里的 Figure 常常就是界面上正在显示的那张）。导出后
  inches / 预览 dpi / zoom 全部不变（`Figure.savefig(dpi=…)` 只是临时改 dpi）。
- **大画布保护**：PNG 超过 1 亿像素（≈400MB RGBA）先弹一句「继续/取消」，
  只说风险，**不改画布尺寸、不偷偷降 dpi**；SVG/PDF 是矢量，不拦。
  实测（占位图，本机）：20×12in 0.18s/0.1MB/0.09GB、30×20in 0.48s/0.2MB/0.22GB、
  40×40in 1.23s/0.6MB/0.58GB，均无内存错误。
- **测试**：新增 `test_canvas_size.py`(45)、`test_canvas_size_view.py`(19)、
  `test_canvas_settings.py`(32)、`test_canvas_export.py`(22)，共 118 条。
  `tests/test_gui` 457 条全绿；全量 `1511 tests / 4 failures`，4 个仍是既有环境问题
  （HMMER 在 C: 盘写不出输出、`compare_db.py` stdout GBK 编码）。

## [0.17.0a1] - 2026-12-01 — OG Analysis ③~⑧ 与在线版逐页对齐

桌面版 OG Analysis 的 ③ 之后各页签原先只做到「能跑」，取数口径、图表分组与导出列
都与在线版（`syri_online/R/pg_module.R` + `pg_utils.R` + `pg_plots.R`）不一致；
本轮按在线版的服务端逻辑逐页重做，并把可比的部分钉成黄金值。

- **页签结构 7 → 8**：补回在线版 ① `Homology Inference`（蛋白 FASTA → WSL2 里的
  OrthoFinder → 结果回填 `OGDataStore`），② Data 之后依次是 ③ Pangenome Composition、
  ④ Core-Pan Curve、⑤ Copy Number Heatmap、⑥ Multi-state OG Association、
  ⑦ Two-state OG Association、⑧ Single OG Search。
- **数据层**：`OGDataStore.og` 按在线版 `derive_og_matrix()` 派生（列 = GeneCount ∩
  性状表基因组，剔除全 0 行并记录 `dropped`），③④⑤ 共用 `pan_matrix()` /
  `pan_classification()`（对应 R 的 `pan_mat()` / `pan_df()`）。
- **③ 组成**：加回数据源切换（GeneCount / 派生矩阵）、纳入基因组勾选、Soft-core 开关与
  `shell_min`；图表补齐 occupancy 分布与「每基因组五类堆叠条」；结果表改为五类汇总
  （Class / OGs / Percent），CSV 仍导整张分类表 —— 与在线版 `tbl_class` / `dl_class_csv` 一致。
- **④ Core-Pan**：修掉图表永远空白的问题 —— 绘图函数按 `Curve/n/mean/lo/hi` 取列，
  而 `summarise_curve()` 实际输出 `n_genomes/Pan_mean/…`，两边对不上就静默出空图。
  现在走 `curve_to_long()`，并按在线版给「95% 区间带 / 误差棒」两种显示。
- **⑤ 热图**：不再 `mat.head(max_og)` 截前 N 行，改用在线版
  `order(Class, -Occupancy, Orthogroup)` + `round(seq(1, L, length.out = max_og))`
  等间距抽样（新增 `pangenome.og.heatmap_order`）；图改为行 = 基因组、列 = OG，
  顶部 OG 类别色带 + 右侧五类堆叠柱；CSV 导完整 `pan_mat`。
- **⑤ 右侧堆叠柱口径可切**：默认按**基因数**（该类 OG 的拷贝数之和，轴标题
  `Number of genes`）—— 参数为 `bar_metric="gene"`；另可切到 `"og"`（有拷贝的
  OG 个数），即在线版 `plot_heatmap` 的原口径（`per_genome_class_counts`，
  轴标题 `Number of orthogroups`）。两种口径都不改矩阵本身，只是柱子的统计方式。
- **⑥⑦ 关联**：加回基因组/性状勾选、最少样本/状态数、BH 或原始 P、显著性阈值、
  每性状标注数、分面列数等参数；⑥ 的火山图按 Trait 分面并给点着色（Positive /
  Negative / Not significant）；⑦ 的箱线图改为**性状值按拷贝数状态分组**（原实现画的是
  拷贝数本身），P 标注位置按 `two_state_plot_data()` 的 `y_position`。
- **⑧ 单 OG**：返回 `Genome / CopyNumber / Value`（原先只给基因组与拷贝数），
  按在线版规则选检验（2 状态且两组各 ≥2 → Welch t，否则 Spearman），图上写方法与 P。
- **新增领域函数**：`og.heatmap_order`、`association.direction_column` /
  `single_og_test` / `single_og_detail`，均照 R 原文逐行对应。
- **黄金值**：新增 `tests/golden/make_golden_og_pages.R` 与 `tests/golden/og_pages/`
  （输入表一并入库），`tests/test_pangenome/test_og_pages_golden.py` 用在线版 R
  实现逐值比对本轮涉及的分类、汇总、热图排序/抽样、Spearman、Welch t 与单 OG 检验
  （P 值误差 ≤ 1e-12）。Core-Pan 曲线仍不与 R 逐点相同：R 用
  `set.seed()+sample.int()`，Python 用 `default_rng()`，只比统计结构（见 DECISIONS）。
- **测试**：全量 `1393 tests, 4 failures, 1 skipped`，4 个失败仍是既有环境问题
  （HMMER 在 C: 盘写不出输出、`compare_db.py` stdout GBK 编码），无新增失败。

## [0.17.0a1] - 2026-11-25 — PanHomo 升级 Phase 4（续）：MCScanX 共线性证据

接入共线性扫描：`synteny` 从 `not_run` 变成可填充的证据。仍未改任何判定算法，
未加权、无统一置信度，也不会因为进了共线性块就自动升级关系标签。

- **MCScanX runner**：新增 `integrations/mcscanx.py`，提供 locate/status、
  `write_gff`（按染色体首见顺序 + 组内起点排序，重复基因名直接拒绝）、
  `parse_collinearity`、`parse_header` 与 `run_mcscanx`。
  三个实测坑写进代码并各有回归测试：
  1. 选项必须放在 prefix **之前** —— `MCScanX syn -s 3` 不报错但静默忽略，
     文件头仍是默认 5。runner 统一 `[exe, *flags, prefix]`，并**从
     `.collinearity` 头回读实际生效参数**与请求值核对，不一致时给 `param_warnings`
     并由 CLI 打印，不静默按默认值算。
  2. `cwd` 与相对前缀会拼成 `out/out/prefix`，报 `Can't open ...`；改为绝对前缀。
  3. gff 命名/格式不对时 MCScanX **不报错**，只在文件头写 `all genes: 0`，
     然后静默输出 0 个块。现在直接抛 `ParseError`，避免把配置错误当成阴性结果。
- **自比对**：新增 `run_self_blast`，用 `blastp -outfmt 6` **标准 12 列**（MCScanX 的
  输入要求）。不复用 `blast.run_blastp`（那是项目自用的 10 列契约），也不给缺失列
  填 0 冒充。
- **证据层**：新增 `homology/evidence/synteny_adapter.py`。块内锚点对 → `present`
  （记录 block_id、块得分/e-value、染色体、朝向、块内位置与 `position_delta`）；
  同一块同一侧的两基因也记 `present` 并标 `same_side`（种内共线性/旁系线索）；
  不在任何块的候选对写 `missing` 并注明「MCScanX 已运行，属阴性」；基因不在本次
  gff 中时写另一条 `missing` 说明（ID 命名空间不一致）。
  `id_map` 必须显式提供，不做后缀裁剪猜测。`merge_synteny_pairs` 按
  (ref_id, candidate_id) 并入已有候选对。
- **CLI**：新增 `homology mcscanx-evidence`（可自跑 blastp 自比对，或直接给
  12 列 `--blast`）；`homology evidence` 加 `--mcscanx-run/-M` 只读导入。
  `homology doctor` 与 GUI 工具状态表新增 MCScanX（无版本号，如实显示
  `version_note` 而不是编造或显示成探测失败）。
- **GUI**：证据视图新增「共线性目录」只读输入，汇总卡片新增「共线性证据」一行。
- **测试**：新增 `tests/test_homology/test_synteny.py`（34 快 + 1 真工具 slow），
  覆盖解析兼容、参数前置回归、绝对前缀、`all genes: 0` 拦截、三种状态语义、
  反向匹配、显式 id_map、标签不得自动升级。真 MCScanX（TBtools 内置）+ BLAST+
  端到端跑通：8 对同源基因 → 1 个共线性块。

- **GUI 修复（本日实机联调发现，仍属 0.17.0a1）**：
  1. 证据视图出结果时整个结果区渲染失败：`summary` 里混进了 `int`
     （`len(bundle.pairs)`、各状态计数），而 `StatChip` 直接把它塞给 `QLabel`，
     抛 `TypeError: QLabel.__init__ called with wrong argument types`。
     `services_b.run_evidence_task` 统一格式化为字符串（千分位），
     `WorkflowPanel._render` 再兜一层 `str()`——一个数值不该让整块结果消失。
  2. 同源鉴定页把「五个工作流」和「主入口/证据」两组页签同屏平分高度，
     780px 窗口下每边只剩约 300px（面板最小 492px），Qt 压不到最小尺寸就让
     **结果卡的预览表与输出文件列表互相压叠**（几何实测：`_tabs` 与
     `_files_list` 相交 62px）。改为**顶层两个入口**：`主入口 · 证据` 与
     `公共工作流（5 步）` 二选一显示、各吃满整页高度；`self.tabs`/`mode_tabs`
     的数量契约不变（5 / 3）。顶层页签用胶囊样式（`#EntryTabBar`）与内层区分层级。
  3. 结果卡在**出结果后**仍会压叠：7 个指标 4 行 + 3 行警告把卡片撑到最小高度
     以上，预览表被挤到和输出文件列表重叠。改为卡片内**纵向 splitter**
     （表格 ↔ 输出文件），指标改 3 列（少一行），`_warn`/`_rows_note` 纵向
     策略设 `Maximum`（自动换行 QLabel 本会抢走空间）。窗口最小高度 640 → 700，
     低于此值结果卡本就放不下。
  4. 全局 QSS 把 `QPlainTextEdit` 当控制台刷成深色，导致「目标基因组」「运行目录」
     等多行输入框全变成黑框。深色样式改为只作用于 `#LogPanel`，
     多行输入框回到与 `QLineEdit` 一致的浅色外观。
  5. 卡片内的空 `QLabel` / 指标容器被全局 `QWidget` 规则刷成页面灰，在白卡上留下
     灰条；改为 `QLabel`/`#ChipHolder` 透明背景。

## [0.16.0a1] - 2026-11-25 — PanHomo 升级 Phase 4（续）：MAFFT/FAMSA + IQ-TREE 基因树证据

按依赖顺序接入比对器与建树：`gene_tree` 从 `not_run` 变成可填充的证据，
但仍不产生任何同源判定、不加权、不自动升级关系标签。

- **比对器**：`integrations/mafft.py` 从 TODO 扩为 MAFFT runner（结果只写 stdout，
  通过 `core.process.run(stdout_path=...)` 完整落盘）；新增 `integrations/famsa.py`
  走官方 `famsa [-t n] <input> <output>`。两者都提供 locate/version/status/run。
  比对本身不是证据 kind，只作为基因树 provenance。
- **IQ-TREE**：新增 `integrations/iqtree.py`（优先 iqtree2，回退 iqtree）与
  `integrations/newick.py`（只抽叶集合与内部分支 support，不重建进化算法）。
  自动识别 1.x/2.x 参数差异（`-b/-pre/-nt` 与 `-B/--prefix/-T`）；本机
  TBtools 的 IQ-TREE 1.6.12 已真工具跑通。
- **证据层**：新增 `evidence/gene_tree_adapter.py`，把 `.treefile` 的拓扑事实
  写成 `gene_tree` 证据；按 (ref_id, candidate_id) 合并进已有候选对，
  任一方不是叶节点时写 `missing` 并说明原因，不伪造拓扑。
  `homology evidence` 加 `--gene-tree-run/-T` 与 `--pair REF=CAND`。
- **CLI**：新增 `homology align`、`homology gene-tree`、`homology gene-tree-evidence`；
  `homology doctor` 与 GUI 工具状态表同步三个工具，复用各集成模块的 status()。
- **GUI**：证据视图新增「基因树目录」「基因树候选对」两项输入，只读合并树证据。
- **测试**：新增 `tests/test_homology/test_gene_tree.py`（12 快 + 1 真工具 slow）、
  进程层 stdout 落盘测试、GUI 树证据合并测试；真 IQ-TREE 1.6.12 E2E 通过。

## [0.15.0a1] - 2026-11-25 — PanHomo 升级 Phase 4（续）：OrthoFinder 导入 + DIAMOND runner

按清单顺序接入剩余证据的前两项；仍未实现执行 OrthoFinder，也未碰基因树/共线性/Ks。

- **OrthoFinder 结果导入**：新增 `homology/evidence/orthofinder_adapter.py`，
  只调用 `pangenome/orthofinder.py` 的既有解析器。OG 内跨物种基因对 →
  `candidate_homolog`；GeneCount 自算交叉校验不一致时拒绝导入；
  只有该 OG 真的存在基因树文件才填 `gene_tree` 证据（物种树只记 provenance）。
  每 OG 默认最多展开 500 对，截断写入 provenance，不静默丢数。
- **DIAMOND runner**：`integrations/diamond.py` 从探测桩扩为建库 / blastp /
  `--outfmt 6` 解析模块；新 `homology/evidence/diamond_adapter.py` 双向比对后
  **复用 `rbh.classify()`**，不重写判定。`method=diamond_rbh` 与 `blastp_rbh`
  分开存；DIAMOND 无 `qcovs`，best-HSP-only 口径下以 `qcovhsp` 适配并在
  provenance 注明。
- CLI：`homology evidence` 增 `--orthofinder-run` / `--diamond-run` /
  `--max-pairs-per-og`；新增 `homology diamond-evidence`。
- GUI：证据视图增 OrthoFinder / DIAMOND 目录输入与展开上限；工具状态改为复用
  `diamond.status()`，doctor 与实际 runner 不再各写一套探测顺序。
- 实测：本机 DIAMOND 2.1.8 用示例蛋白双向跑出 28 对（12 strict / 16 candidate），
  证据表与 JSON 回读正常。新增 `tests/test_homology/test_evidence_integrations.py`
  （9 快 + 2 slow 真工具 E2E），真实 DIAMOND E2E 已单独跑过。

## [0.14.0a1] - 2026-11-25 — PanHomo 升级 Phase 4（首批）：证据层 + Sequence/RBH 接入

按升级报告 §4.3 / §5 Phase 4 先搭结构、只接已有数据，**没有实现新算法、没有改任何判定**。

- 新增 `homology/evidence/`：`EvidenceItem` / `HomologyEvidence` / `EvidenceBundle`
  与 TSV/JSON 落盘。七种证据类型各自独立；`present / missing / not_run` 明确区分。
- 红线写成可执行校验：不做加权求和、不生成统一置信度分数；
  `strict_rbh` 必须有 RBH strict 直接证据；
  `putative_ortholog / paralog / putative_homeolog` 必须有基因树或共线性证据，
  仅有亚基因组 A/C 会报错。
- 只读适配器：`from_pathway_run()` 读 hits → `rbh` + `sequence`（三类结果全保留）；
  `from_family_sequence_run()` 读 B1 成员 → `sequence`，RBH 明确 `not_run`。
  Pfam/HMM 结果直接拒绝，不把 domain 伪造成 sequence 证据。
- CLI 新增 `homology evidence`（`--pathway-run` / `--family-run` 可重复）；
  GUI 在编排层叠加「证据视图（只读）」页与独立 runner，原五页签、六个旧 CLI
  子命令和三套判定算法均不变。
- 产物：`evidence_pairs.tsv` / `evidence_items.tsv`（一对 × 七类型，未接入写 not_run）
  / `evidence_report.json`（无损回读）。
- 测试：新增 `tests/test_homology/test_evidence.py`（11 例）与
  `tests/test_gui/test_module_b_evidence.py`（5 例）。

## [0.13.0a1] - 2026-11-25 — PanHomo 升级 Phase 3：Pathway / Gene Family 两个主入口

按升级报告 §5 Phase 3「先跑通」实施：新增编排层，**五个工作流面板、六个旧 CLI
子命令与三套判定算法全部保留**，本轮没有改任何 hits/members 列契约。

- 新增 `homology/modes/`：`common.py`（显式 `Genome_ID=路径` 目标声明、TSV/JSON
  清单、映射表元数据回填）、`pathway_mode.py`、`family_mode.py`。
- **Pathway 主入口**：参考基因集 × 多基因组，逐基因组调用既有 `run_pathway`；
  汇总全部候选（strict / candidate / unresolved 都保留，不做 top-hit 截断），
  通过 Phase 2 的 `gene_protein_map.tsv` 回填 Gene_ID / 染色体 / 亚基因组。
- **Gene Family 主入口**：`sequence`（每 FASTA = 一家族）与 `pfam`（每 HMM = 一家族）
  两种 Method 严格分离；逐「家族 × 基因组」归因，输出候选成员、A/C 分布、
  family × genome 矩阵；成员恒为 `candidate`，不产生 ortholog/homeolog 判定。
- CLI 新增 `homology pathway-mode` / `homology family-mode`（旧命令不变）。
- GUI 在五个工作流之外**叠加**两个编排页签与两个独立 runner；`self.tabs`
  仍是原来的五页，既有结构测试不受影响。
- 新增 `tests/test_homology/test_modes.py`（10 快 + 1 slow 真实工具端到端）。
  实测用示例数据跑通：Pathway 16 条候选（4 strict / 12 candidate）、
  Sequence Family 16 条成员、Pfam 8 条成员，A/C 分布与矩阵正确。
  快速全量回归 **908 passed, 100 deselected**（1 个 pytest 临时目录批量清理
  被安全策略拦截，非测试失败）。

## [0.12.0a1] - 2026-11-24 — PanHomo 升级 Phase 2：统一基因组注释数据模型

按 `docs/HOMOLOGY_UPGRADE_PLAN.md` 的推荐口径实施（`OrthoFinder` 只复用结果导入，
不新增执行器；其余口径见报告 §8）。**既有 Module B 产物与三套算法一行未改**。

- 新增 `homology/genome/`：`annotation_model.py`（GenomeAnnotation / GenomeSpec /
  GeneRecord / TranscriptRecord / CDSSegment / ProteinRecord）、
  `genome_manager.py`（多基因组清单加载 + 注释构建）、
  `gene_protein_map.py`（旧 12 列 + 追加 5 列的统一 ID 映射）。
- `gff_parser.py` 只追加：保留 GFF 第 2 列 source（`Gene.source` / `Transcript.source`
  / `GffIndex.source_values`）与 CDS 精确坐标段（`Transcript.cds_segments`）；
  既有计数与列契约不变。
- `CleanConfig` 增加可选 `annotation_manifest` / `annotation_genome_id`；显式传入时
  并行输出 `genome_annotation.json` 与 `gene_protein_map.tsv`，并校验清单里的
  GFF/PEP 与本次输入一致。默认行为完全不变（仍是原来的 7 个文件）。
- CLI `homology clean` 增加 `--annotation-manifest` / `--genome-id`。
- 元数据一律显式提供，不从文件名、染色体名或 GFF source 推断物种/亚基因组；
  缺失留空并在 provenance 标注来源。旧版 12 列映射表读取时自动补空列。
- 新增 `tests/test_homology/test_genome_model.py`（14 例）。快速全量回归
  **898 passed, 99 deselected**（1 个 pytest 临时目录批量清理被安全策略拦截，
  非测试失败）。

## [0.11.2a1] - 2026-11-24 — 图卡与图片统一：消除画布下方空白

- `FigureView`：父容器 `QScrollArea` 会把图卡拉满视口，原先只设 `minimumHeight`
  导致扁图（宽高比 ~2.2）按宽度缩放后画布下方空出 85–171 px（视口的 18%–36%）。
  现在同时设高度上限，让卡片严格贴合「工具栏 + 画布」，空白降到 7 px；画布
  也随更宽的视口放大（626 → 715 px）。`clear()` 时解除上限。
- `charts.figure_png_bytes()`：去掉 `bbox_inches="tight"`，导出 PNG 的宽高比与
  窗口画布一致（此前 626×275 的窗口对应 1119×468 的 PNG，比例 2.28 vs 2.39）。
- 新增 `tests/test_gui/test_figure_layout.py`（2 例）：PNG 宽高比、图卡无空白。

## [0.11.1a1] - 2026-11-24 — 图形交互化：界面缩放平移 + 浏览器 hover 图

按用户选定的 ①+② 路线落地（不做 GUI 内嵌 WebEngine，避免 +200 MB 打包体积）：

### ① 界面内可缩放平移

- `gui/widgets.FigureView` 从「QLabel 显示一张 PNG」改为 `FigureCanvasQTAgg` +
  `NavigationToolbar2QT`：工具栏给出放大、框选缩放、平移、上一步/下一步/复位；
  滚轮缩放、右键拖拽平移。24 个图函数一行没动。
- 等比缩放改成**降 figure dpi**（不是缩 QPixmap）：字号与线条按同比例缩，小画布
  上标签不会互相压住。`set_width_fit()`、短图贴顶、滚动区行为全部保留。
- `set_figure(..., data=...)` 新增可选参数，把画图用的原始聚合表交给交互层；
  不传时行为与改动前完全一致。PNG/SVG 另存仍按 300 dpi 重出图。

### ② Plotly 交互 HTML

- 新增 `gui/interactive.py`：15 个图卡名各有一个 builder，消费 **GUI 已持有的聚合表**
  （不重算 SV、不塞原始行进 HTML），复用 `visualization/` 的 KDE / 泳道 / 矩阵函数。
  hover 显示真实数值（样本 / 类型 / 长度 / 区域 / 计数），点图例开关、缩放、平移。
- `FigureView` 加「交互 HTML」按钮：用系统默认浏览器打开单文件 HTML；plotly.js
  内联，**断网可开**。没有专用 builder 的图（如结构投影）退回「静态图嵌 plotly
  画布」，仍可缩放平移，不会点了没反应。
- HTML 报告升级：`report.Figure` 增 `interactive_html`，`report.render()` 整份只插一次
  plotly.js；`figure_from_fig(..., name=, data=)` 传了名字才生成交互 div，不传则
  与旧版逐字一致。Module B 报告已接线。

### 验证

- `tests/test_gui/test_interactive.py`（8 例）：builder 的 hover 带真数值、三种堆叠
  模式、KDE 复用、热图计数、静态兜底、HTML 自包含。
- `validation/online_sv/shoot_gui_sv.py` 重拍 15 张真界面截图：工具栏出现在每张图
  上方，图内文字无豆腐块。
- 全量（排除 slow）：**882 passed, 99 deselected**。

## [0.11.0a1] - 2026-11-19 — 结构变异页对齐在线版（R/Shiny）的呈现

基准是 `D:\syri\syri_online`（部署在公网的 R/Shiny 版），逐项照
`ui.R` / `R/gb_shared.R` / `R/gb_plot.R` / `R/syri_plot.R` / `server.R` 的实现落地，
不是凭印象重画。本版走「读已有 `.out` + 对应 GFF3」这条路，数据来源不同，
**呈现规格一致**。

### 页面结构（与在线版同名同序）

左栏四卡：① 数据源 / ② 变异类型（20 类多选 + 4 个预设）/ ③ 长度过滤 / ④ 绘图选项；
右侧四页签：

| 页签 | 内容 |
|---|---|
| ① 数据总看板 | 4 张 KPI（样本数 / SV 记录数(不含 SNP) / 结构重排 SR / 短变异 ShV）+ 5 张图 + 共享 SV 表 |
| ② 类型统计 | 计数矩阵宽表（类别/类型/说明 + 每样本一列）+ 类型构成堆叠柱 + 长度密度曲线 |
| ③ 基因查询 | 查询卡 + 4 张 KPI + 基因信息 / 窗口内 SV 计数(两视图) / 逐基因视图(三视图) / 存在缺失矩阵 / 命中明细 / 结构投影 |
| ④ 结构变异明细 | 按样本读 `sv_detail`，默认「结构重排 SR」（在线版固定 SR；本版库里有 SR/AL/NOTAL，所以给一个大类下拉） |

看板五张图与在线版逐字对应：`Total SV records per sample`、`SV type composition`、
`SV density: sample × chromosome`、`SV length distribution per sample (non-SNP)`、
`SV sharing across samples`；前三张的类型构成柱支持 `stack` / `percent` / `dodge_log`
三种模式（复用 Core 的 `type_stack_data` + `plot_type_stack`，堆叠与对数轴互斥）。

### 数据层：扫描一次，画图不再重读 `.out`

`services.scan_files()` 的 payload 新增 `sample_class` / `sample_len` / `len_samples` /
`type_wide`。长度分位（P0/P10/P25/P50/P75/P90/P100）与「每样本×类型」的长度样本都在
扫描时算好（每组合等距抽样上限 6000 条），所以切页、改带宽、改样本都不用再碰
268 MB 的 `.out`。样本名统一走 `gb_sample_name()`（`zs11_darmor → darmor`），
与库内、与在线版一致。

### 修复（都是「看起来像没数据/画错了」的那类）

- **长度密度曲线：15 个样本被排成一列 39 英寸高的长条**。`plot_density(facet=True)`
  原来按 `(n, 1)` 子图竖排，每个子图只剩十几像素，曲线像一条直线。改为
  `facet_wrap` 的网格排法（`ncol = min(4, ceil(sqrt(n)))`），轴标题用
  `fig.supxlabel/supylabel` 只标一次，图例统一放右侧；刻度按「每两个数量级一个」标，
  x 范围收在数据本身的范围上。逻辑口径不变（KDE 在 log10 长度域、面积归一到 1）。
- **默认勾选 19 类 → 改回在线版的「全部」五类**（`GB_ALL_TYPES` =
  DUP/INS/DEL/INV/TRANS）。19 类时类型构成柱的图例挤成一片、密度图的 x 轴刻度糊成
  一团；在线版本版本只收录这五类，`server.R` 里也是 `selected = GB_ALL_TYPES`。
  库里 20 类都还在，点「全部」或「结构变异」随时放开。
- **图内中文豆腐块**。matplotlib 默认字体没有汉字，`Glyph missing` 出来的是一排方框：
  - `(B侧未比对)` 作为染色体标签进了画布 → 画布上用 `(B unaligned)`（与在线版
    `SYRI_UNPLACED` 同名），表格里照旧中文；
  - 两处空图提示（基因模型没有转录本 / 没有可显示的基因结构）改英文。
  新增 `test_figures_never_render_cjk`：把标题/轴/刻度/图例/注释的文字全收起来查
  CJK，越界就失败。
- **高图被压成一条线**：`FigureView` 原来只按「宽高都塞进可视区」缩放，分面图这种
  高图会被压扁。新增 `set_width_fit()`：按宽度铺满、卡片跟着变高（外层页签本来就能
  滚）；视口尺寸变化时重算预览（`resizeEvent`），不再停在「第一次显示时」的大小；
  比卡片矮的图贴顶显示，不再吊在中间。
- **「有 SV 的基因」恒为 0**：`query_stats()` 按小写列名找列，而命中表的列名是大写
  `Gene`/`Sample`。改为大小写兼容取列。同类问题在 `_regroup()` 也修了。
- **明细页首屏一片 NOTAL**：`ORDER BY ChrA` 把 `ChrA IS NULL`（B 侧未比对区）排在
  最前。改为 `ORDER BY (ChrA IS NULL), ChrA, StartA`，并默认按 SR 过滤。
- **热图标题被副标题覆盖**（`set_title` 调了两次）：副标题改用 `ax.text`。
- **INS/DEL 轨道只剩 8 条泳道**：GUI 服务层漏传 `all_samples`，窗口内没有
  INS/DEL 的样本被丢掉。在线版 `server.R` 传的是 `samples_r()`（agg_sample 全集），
  CLI 的 `plot insdel` 也传了；改为从 `agg_sample` 读全集并传入，空泳道补回
  （如 `ganganF73 (0)`、`westar (0)`）。新增 `test_insdel_track_keeps_empty_sample_lanes`。

### 验证

- `validation/online_sv/`：`shoot_online.py` 抓在线版四页（1650×3400 全页），
  `shoot_gui_sv.py` 在真界面上点按钮走一遍（选目录 → 扫描 → 切页 → 填基因 → 查询 →
  加载明细），出 15 张截图；扫描结果 pickle 缓存，改排版不用重扫两分钟。
- `validation/online_sv/ALIGNMENT.md`：逐页对照表 + 「本版有意差异」清单。
- `tests/test_gui/test_sv_dashboard.py`（13 例）：payload 完整性、宽表四列、
  KPI 与命中表一致、按 ≥N 样本过滤后重算、共享表中文表头、明细默认 SR 与排序、
  7 张图渲染与空输入占位、`(B侧未比对)` 的 ASCII 替身、图内无中文。
- `tests/test_viz/test_syri_plots.py` 增加分面网格用例。
- 全量：`971 passed, 1 skipped`（跳过的是「PATH 上仍有 hmmsearch」那条）。

## [0.10.3a1] - 2026-11-19 — GFF 注释联调：基因内 SV 复核 + 三处修复

### 验证：用户上传的 GFF 能不能正确判定「基因里的 SV」

新增 `validation/gff_gene_sv/`（脚本 + 报告 + 截图），实测 `Bna_ZS11.gff3`
（125.6 MB / 100,919 基因 / 107,233 转录本 / 0 跳过，解析 4.4 s）配合
`zs_NYsyri.out`（358 MB）：

| 检查 | 结果 |
|---|---|
| GFF 坐标 vs 库内注释 | 290/290 一致 |
| 基因体内命中（工具）vs 独立重算 | 1372 = 1372，逐条一致 |
| 窗口 / 基因体 / CDS 标签差异 | 0 / 0 / 0 |
| 转录本 ID 可直接查询 | OK |
| 过滤（DEL ∧ 100–100000bp） | 35 条，越界 0 |

独立重算用脚本里另写的朴素 GFF/SYRI 解析器（**不 import** 项目解析代码），
避免「用同一份实现证明自己正确」。明细见 `validation/gff_gene_sv/REPORT.md`。

### 修复

- **用户配置被测试污染，界面查到空库（真实缺陷）**：`gui.state` 把配置文件路径写成
  模块级常量，`PANVAR_CONFIG_DIR` 在 import 之后设了也没用，于是
  `test_sv_gff` 里的 `set_paths(db_path=临时库)` 直接写进了用户的
  `%APPDATA%\PanVariome\gui.json`。下次开界面就用这个（早已删除的）临时库查 SV，
  现象是「基因查询 0 条命中」，看着像功能坏了。
  * 配置路径改为 `config_path()` 每次调用重新解析；
  * 启动时校验 `db_path`：失效则回退默认库并记 `AppState.warnings`（不再静默 0 命中）；
  * `tests/conftest.py` 增加会话级 `PANVAR_CONFIG_DIR` 隔离；
  * 新增 `tests/test_gui/test_state_config.py`（4 例）覆盖上述三条。
- **命中表里 Region 列被挤出可视区**：11 列在 1500 px 窗口下放不下，`Region`
  （判断 SV 在不在基因里的唯一依据）原来排在最后一列，用户根本看不到。
  显示列序调整为 …… Type → **Region** → Length，导出/CSV 仍保持 R 版列序。
- **基因模型图横轴读不出坐标**：几百 bp 的基因会触发 matplotlib 的 offset 记法，
  刻度变成 50/100/400 + 「+7.6955e7」。改为绝对坐标 + 千分位；标题 `(+ >)`
  改成 `(+ strand)`（箭头容易被误读成正文里的一个符号）。

## [0.10.2a1] - 2026-11-19 — 结构变异页重排版 + SV 筛选（对齐 R 版）

### 排版

- **结构变异页改为左右分栏**：左侧窄列（扫描输入 / 筛选 / 基因查询，可滚动），
  右侧结果区独占剩余宽度。
  * 之前三块卡片纵向堆叠，图被压在卡片里只有 150–340 px 高，基本看不清；
  * 现在图随窗口拉伸，类型分布图从约 600×260 变成约 760×500。
- 扫描结果与基因查询改为右侧**两级标签**（① 扫描结果 / ② 基因查询），
  不再和输入混在一起。
- 修左侧挤压：卡① 拆成「数据目录 / 文件名 / 操作」三行；预设按钮与长度快捷键改 2×2；
  基因输入框独占一行（此前被压到只剩 “I”）；左列宽度 392 → 452。

### 新增：SV 筛选（对齐 R 版侧栏）

- **类型多选**：20 类（SR 7 / SHV 6 / AL 6 / NOTAL），预设按钮
  「全部 / 结构变异(除 SNP) / 默认5类(DUP,INS,DEL,INV,TRANS) / 清空」；
  默认勾选「结构变异」，与扫描口径（默认不含 SNP）一致。
  * 作用范围：**扫描图表 + 基因查询**。
- **长度区间**：min/max 输入 + 快捷键「不过滤 / ≥50 bp / ≥1 kb / ≥10 kb」；
  * 作用范围：**基因查询**（扫描图是聚合计数，不含长度，界面上已注明）。
- 类型改动即时重画扫描图；清空后按「全部类型」处理并在标签上说明
  （避免「清空 → 静默返回 0 条」这种反直觉行为）。

### 图表

- 类型分布图新增**纵轴切换**：`各类汇总（对数）` / `百分比（堆叠）` / `绝对数（堆叠）`。
  * 单样本上百万条时，绝对数堆叠会把次要类型压成一条边（实测 DEL 556,183 与
    CPG 4,967 在同一根柱上完全看不出差别）；对数横向条形能同屏比较 1e6 与 1e0。

### 修复

- **`--types DEL,INS` 静默返回 0 条**（真实缺陷）：`FilterSpec.from_values` 原先把
  整个字符串当成**一个**类型名。CLI 文档写的是「逗号分隔」，实际 `--types DEL,INS`
  查不到任何记录，而 `--types DEL` 正常——很难被发现。
  现按 `,` `;` 与空白拆分并去重；`""`、`" , "` 仍视为「不限」。
- 左侧控件重叠：「文件名正则」一行塞了 5 个控件导致文字互相覆盖。

### 测试

- `tests/test_sv/test_filter.py` +5 项（逗号/分号/空格拆分、去重、空串语义）。
- `tests/test_gui/test_sv_filters.py` 12 项（词表对齐 R、预设、长度校验、
  过滤真正作用到查询：类型 4→1→3、长度 ≥1000 → 2）。

## [0.10.1a1] - 2026-11-19 — 结构变异页支持「用户自带 GFF 注释」

### 新增

- **`sv/gene_source.py`**：把「基因坐标 + CDS/UTR 片段」抽成 `GeneSource` 接口，
  两个实现：
  * `DbGeneSource`：沿用建库时导入的注释表（**原行为，一字未改**）；
  * `GffGeneSource`：现读 GFF3（gene/mRNA/exon/CDS/UTR），不依赖库里有没有这套注释。
  * GFF 没写 UTR 时，用 `exon − CDS` 按链方向推断 5'/3' UTR —— 否则 CDS 之外的
    区段会被误判成 Intron。
  * 支持直接输入**转录本 ID** 反查基因；找不到时给出前缀相近的候选。
- **`sv.query.query_gene/query_genes` 新增 `source=` 参数**：注释与 SV 来源解耦，
  查询链路只有一条（不复制第二份实现）。默认行为不变，CLI 与既有调用零影响。
- **结构变异页新增「参考注释 GFF3（可选）」输入 + 「读取注释」按钮**：
  * 指定后，基因窗口、CDS/UTR 区域判定、结构图全部以该 GFF 为准；
  * 库仍只提供 SV 记录 —— **换注释不需要重建库**；
  * 「读取注释」在后台线程解析（真实注释 120 MB / 10 万基因约 4.6 s，不冻结界面）；
  * 给了 GFF 时「结构图」改画**基因模型**（外显子 + CDS + 链向），不再要求库里有 `cds` 表。

### 修复

- 结构变异页扫描卡片在「还没有结果」时仍占 340 px，把查询结果推到屏外；
  改为空态 150 px、出图后撑到 340 px。
- 基因模型图例文字用内联浮动文本会压住刻度标签，改为写进 x 轴标签；
  单转录本基因的方块过薄、上下留白过多，按转录本数量自适应加粗与收紧。

### 验证

- **同基因交叉验证**（`BnaA01G0000100ZS`，真实库 + 真实 GFF）：
  坐标 `scaffoldA01:124,814-125,347` 一致、命中 **96 条**一致、
  区域分布 `Flank 65 / CDS 31` 完全一致。
- 新增 `tests/test_sv/test_gene_source.py`（13 项）与
  `tests/test_gui/test_sv_gff.py`（5 项）。
- 其中关键用例：**库里只有 `sv` 表、没有任何注释表**，仅凭 GFF 也能正确查询并判定 CDS/Flank。

## [0.10.0a1] - 2026-11-19 — P10：Windows 打包与部署验证

### 新增（应用路径层）

- **`core/apppaths.py`**：统一解析「只读资源 / 可写用户数据 / 外部工具」三类路径。
  * `resource_root()` 打包后指向 `_MEIPASS`（ONEDIR 是 `_internal`，ONEFILE 是临时目录）；
  * `app_dir()` 始终是 exe 所在目录（`tools/` 在那儿找）；
  * 配置 → `%APPDATA%\PanVariome`，日志/缓存/默认输出 → `%LOCALAPPDATA%\PanVariome`；
  * `PANVAR_CONFIG_DIR` / `PANVAR_DATA_HOME` / `PANVAR_RESOURCE_DIR` 可覆盖（绿色版与测试）；
  * `ensure_user_dirs()` 启动时建目录，失败不阻断启动。

### 新增（打包）

- `build/windows/`：`entry_gui.py`、`entry_cli.py`、`panvariome.spec`（ONEDIR，GUI 与 CLI 各一个 exe）、
  `panvariome_onefile.spec`、`installer/PanVariome.iss`。
- **ONEDIR 191 MB / 启动 2.0 s**；**ONEFILE 85 MB / 启动 5.3 s**。
- **安装器已编译**（Inno Setup 7）：`PanVariome-Setup-0.10.0a1.exe`，61 MB，零警告。
  编译期修掉 4 个缺陷：`PrivilegesRequired` 缺省为 admin 导致卡 UAC、命令行覆盖开关未开、
  快速启动栏用了 per-user 路径、`desktopicon` 未 `checkedonce`（静默安装无桌面图标）。
  另记录：Inno 7 的 ISCC 改用 `--define=NAME` 语法。

### 修复

1. **工具搜索写死开发者本机路径**（打包阻断级）：`blast.DEFAULT_SEARCH_DIRS` /
   `hmmer.DEFAULT_SEARCH_DIRS` 含 `C:/Program Files/TBtools/bin`、`D:/syri/tools/...`。
   改为「调用方指定 → 随包 `tools/` → 本机常见目录」，**随包优先**（避免别的 HMMER 版本改变 E-value）。
2. **ONEDIR 被判成单文件**：PyInstaller 6 的 ONEDIR 也设 `_MEIPASS`（指向 `_internal`）。
   `is_onefile()` 改为判断 `_MEIPASS` 是否在程序目录之下。
3. **`resource_root()` 误用 `app_dir()`**：打包后资源在 `_internal`，混用会导致示例数据找不到。
4. **`ensure_user_dirs()` 未接线**：隔离测试里 `%LOCALAPPDATA%` 下没有建任何目录。
5. **示例数据定位改为 `apppaths.resource_path()`**：不再用 `__file__` 拼相对层级。
6. **GUI 配置迁到 `%APPDATA%\PanVariome`**（原 `%USERPROFILE%\.panvariome`，会被 OneDrive 同步）。
7. **设置页新增「程序与数据位置」**：显示运行形态与全部关键路径，便于排障；整页加滚动。

### 测试

- 新增 `tests/test_core/test_apppaths.py`（16 项）：开发/ONEDIR/ONEFILE 三形态、
  中文与空格路径、可写性、工具目录优先级、示例资源定位、冻结态配置默认值。
- **全量回归：918 passed, 1 skipped**（902 → +16）。
- 打包产物功能对账：`clean` 9 行映射、`pfam` 4 条成员、真实 3.74 GB 库 96 命中，均与开发环境一致。

### 文档

- `docs/P10_PACKAGING_AUDIT.md`、`docs/PACKAGING_REPORT.md`、
  `docs/WINDOWS_INSTALLATION.md`、`docs/DEPENDENCY_LICENSES.md`。

## [0.9.0a1] - 2026-11-19 — P9.3：可视化、统一导出、HTML 报告

### 新增（可视化层）

- **`gui/charts.py`**：13 个 Figure 构造器，全部不 import Qt。
  * Module A：类型分布、染色体热图、基因窗口计数、区域构成、存在/缺失矩阵、
    基因×材料矩阵、类型计数 —— **直接复用** `visualization/` 既有函数；
  * Module B：清洗统计、通路三分类、序列家族一致度、Pfam domain/E-value、
    三路来源构成 —— P9.3 新增（Core 原本没有）。
  * 空输入一律返回占位图，不抛异常。
- **`gui/widgets.FigureView`**：界面内嵌图预览；按宽度缩放 + 垂直滚动（不裁切），
  支持存 PNG/SVG；换图时关闭上一张 Figure，避免长跑内存线性增长。

### 新增（统一导出）

- **`gui/export.py`**：`ExportItem`/`ExportPlan`/`run_export`。
  * 表 → CSV/TSV（`utf-8-sig`，Excel 双击不乱码）；图 → PNG/SVG（300 dpi）；
    原始产物 → 原样字节复制。
  * **不静默覆盖**：默认自动改名 `_1`；可选跳过/覆盖。
  * Windows 合法文件名：剔除 `<>:"/\|?*`、控制字符、保留名（CON/PRN…）、结尾点与空格；
    中文名保留；超长名保留扩展名截断。
  * 大表直接 `to_csv` 落盘，不拼字符串。
- **`gui/widgets.ExportDialog`**：勾选内容 + 选格式 + 前缀 + 覆盖策略；
  完成后列出文件并提供「打开目录」。

### 新增（HTML 报告）

- **`gui/report.py`**：单文件 HTML，图以 base64 内嵌；表只放前 30 行并给完整表链接；
  含版本/时间/输入/参数/摘要/方法/注意事项。
  * 示例数据集自动加 `synthetic demo data` 横幅，注明坐标不代表真实位点。
  * 表格单元格做 HTML 转义（防注入）。

### 改进（GUI 集成）

- **结构变异页**：扫描结果区改为「表格 / 类型分布 / 染色体热图」；
  查询结果区扩为 8 个标签（3 表 + 每样本计数 / 区域分布 / 存在矩阵 / 矩阵表 / 结构投影）；
  新增「结构图」按钮（复用 `gene_structure` + `structure_geometry`）。
  * 整页套 `QScrollArea`：三块卡片加图会超过窗口高度，不套滚动区会被直接裁掉。
- **Module B 五个工作流**：结果区统一为「表格 / 图」两个标签，
  底部新增「导出…」与「报告」按钮；报告自动带上当前图与方法说明。

### 修复

- **图内中文渲染成方块**：matplotlib 默认字体无 CJK。按项目既有约定
  （图内文字统一英文，与 R 版一致）改写新增图的标签与标题。
- **图被裁切**：FigureView 原先按标签尺寸整体缩放；改为按宽度缩放 + 滚动。
- **导出清单缺当前图**：`collect_from_result` 增加 `figure` 参数。

### 测试

- 新增 `tests/test_gui/test_visual_export.py`（51 项）：图构造/空输入/缺列、
  文件名与覆盖策略、导出格式与失败路径、报告渲染与转义、Qt 组件。
- **全量回归：902 passed, 1 skipped**（4 分 26 秒）。
  增量对账：851（0.8.0a1）→ +51（可视化/导出/报告）= 902。

## [0.8.0a1] - 2026-11-19 — P9.2：Module B 五个工作流 + 配套示例数据集

### 新增（示例数据集 R2）

- **`data/examples/module_b/`**：10 基因 / 12 转录本 / 2 条假染色体的小数据集，
  含 `example.gff3`、`example.proteins.fasta`、`reference/{family_reference.fasta,Pkinase.hmm}`、
  `metadata.json`、`README.md`。
  * **蛋白序列真实**（仓库内 8 条 UniProt：ABL1/EGFR/SRC/AKT1/AKT3/LYSC/INS/RS4），
    **基因结构构造**，README 与 metadata 均明确标注不可用于生物学结论。
  * 覆盖：单/多转录本、长度不同择长、等长并列、末端/内部终止符、IUPAC 模糊码、
    Pfam 阳性、阴性对照。CDS 总长 = 3×（去 `*` 后长度），有测试逐条校验。
  * 生成器 `scripts/make_example_dataset.py`（确定性，可复现）。

### 新增（GUI 五个工作流）

- **`gui/services_b.py`**：`run_clean_task` / `run_pathway_task` / `run_family_seq_task` /
  `run_pfam_task` / `run_summarize_task`，统一返回
  `{summary, rows, n_rows, files, out_dir, warnings}`，不 import Qt。
- **`gui/pages/module_b/`**：`base.WorkflowPanel`（校验 / 进度 / 取消 / 渲染 / 导出）
  + 五个子类只写表单与调用。
- **同源鉴定页改为 5 个标签页**，每页独立 `TaskRunner`（共 6 个，含工具探测），
  避免「清洗还在跑时点 Pfam 没反应」。
- 结果预览按「证据优先」排列：通路显示 identity/qcov/evalue/bitscore/分类，
  Pfam 显示 domain 坐标与覆盖率；超出 500 行只预览，完整数据在输出目录。
- 语义边界写在界面上：candidate ≠ 直系同源、B1 ≠ RBH、三路未合成统一置信度。

### 修复

- **BLAST+ 拒绝含中文 defline 的 FASTA**（影响面广）：
  TBtools `makeblastdb 2.12.0` 对 header 里的 UTF-8 中文直接报
  `does not match input format type`。两处修复：
  1. `cleaning/id_mapper.ascii_safe()`：清洗写出 FASTA 时把描述里的非 ASCII 换成 `_`
     （只动描述，不动 ID）；
  2. `integrations/blast.find_non_ascii_defline()`：建库前预检并给出可操作建议。
- **表单被 QFormLayout 撑开**：输入卡片加尾部 stretch；「高级参数」按钮左对齐固定宽度。
- **长路径输入框只显示尾部**：`PathPicker.set_path()` 把光标移到开头。

### 测试

- `tests/test_examples/test_module_b_example.py`（17 项）：结构自洽 + 真跑清洗。
- `tests/test_gui/test_module_b_services.py`（21 项）：示例加载、校验、坏输入、
  清洗、BLAST/HMMER 链路、汇总口径、错误上报。
- `tests/test_gui/test_module_b_panels.py`（9 项）：标签页、示例按钮、执行、
  预览导出、协作式取消。
- 截图脚本：`validation/p9/shoot_module_b.py`（真实平台渲染）。
- **全量回归：851 passed, 1 skipped**（3 分 33 秒）。
  增量对账：804（0.7.0a1）→ +17（示例数据集）+21（Module B 服务）+9（面板）= 851。

## [0.7.0a1] - 2026-11-19 — Phase 9 启动：PySide6 桌面端（P9.1）

### 新增（GUI 骨架）

- **`panvariome/gui/` 新包**：`app.py` / `main_window.py` / `state.py` /
  `services.py` / `workers.py` / `widgets.py` / `theme.py` + `pages/`。
  * 三条硬约束：GUI 不重新实现分析逻辑（一律调 `sv.*` / `homology.*`）；
    重活一律走 `QThreadPool`；服务层不 import Qt（可脱离显示器单测）。
  * `services.py` 的 `scan_files()` 逐文件上报进度，坏文件**不中断整批**
    （行内标注「失败：…」）。
  * 取消是**协作式**：`ctx.check()` 抛 `Cancelled`，语义为「当前文件处理完就停」，
    界面文案如实说明，不承诺秒停。
  * 主题用内联 QSS（零外部资源，便于 P9.3 打包）；不用 `QMenuBar`
    （Windows 原生菜单栏会跑到侧栏上方，视觉错位）。
- **CLI `panvariome gui`**：未装 PySide6 时给出可操作的安装提示并退出码 1。
- **`--screenshot` / `--page`**：无显示器环境下渲染一帧 PNG 后退出，便于自动化验收。

### 新增（P9.1 可用功能）

- **概览页**：环境自检（与 `doctor` 共用同一套检查）、当前库 meta
  （15 材料 / 100,919 基因 / 32,471,912 SV / 2,873,839 共享 SV）、快速入口。
- **结构变异页**：数据目录 + 文件名正则 + 递归 → 列文件 → 逐文件扫描
  （记录数 / SR / AL / ShV / NOTAL / SNP）→ 基因窗口查询
  （多基因逗号分隔、侧翼可调，三张表：基因 / 命中明细 / 按样本）。
- **设置页**：数据目录 / 库 / 注释 / 输出目录，改完即生效并持久化到
  `~/.panvariome/gui.json`；同页列出对应的 `PANVAR_*` 环境变量。
- **同源鉴定页（P9.1 范围）**：Module B 外部工具自检；五个业务步骤标注 P9.2，
  并在页面上写明「GFF3 与蛋白 FASTA 必须同一注释发布」这条真实数据验证得出的前提。

### 修复

- **`doctor` 误报「数据库不存在」**（Phase 8.1 的 R1）：默认库名写死
  `db/gene_browser.db`，实际交付常叫 `gene_browser.full.db`。
  `config._default_db_path()` 改为「默认名缺失时，仅在 `db/` 下候选**唯一**时回退」；
  多候选仍不猜，`doctor` 会列出候选并提示用 `--db` 指定。
  新增 `tests/test_core/test_config.py`（7 项）。
- **`doctor` 检查逻辑抽到 `core/doctor.py`**：CLI 与 GUI 共用一份，
  避免两处实现漂移；CLI 只负责 Rich 渲染。

### 修复（联调阶段暴露的三个 GUI 缺陷）

1. **局部函数当槽导致静默失效**：`_probe` 里定义的 `done()` 在方法返回后失去
   强引用被回收，PySide 的连接不持有它 → 信号发出但槽不执行、不报错，
   界面永远停在「探测中…」。改为绑定方法 `_on_tools_done` / `_on_tools_failed`。
2. **全局共用 `TaskRunner`**：首页启动即跑环境自检，其它页面的按钮在这期间
   被静默忽略（`submit()` 返回 `None`，页面直接 return）。改为**每页一个 runner**，
   状态栏按「任一 runner 忙」汇总。
3. **工具探测各写一套**：GUI 原先用 `probe.locate()`，它不查 TBtools 目录、
   版本参数也不对（BLAST+ 认 `-version`、HMMER 认 `-h`），导致
   「blastp 未找到」「版本 = USAGE」的假报警。改为复用
   `blast.status()` / `hmmer.status()`，实测 6/6 可用、版本正确。

回归测试：`test_homology_probe_fills_table`、`test_pages_have_independent_runners`
（`tests/test_gui/test_window.py`）。踩坑记录见 `docs/GUI.md` 第 8 节。

### 测试

- 新增 `tests/test_gui/test_services.py`（15 项，无需 Qt）与
  `tests/test_gui/test_window.py`（11 项，offscreen 平台，含异步链路回归）。
- **全量回归：804 passed, 1 skipped**（3 分 30 秒，Python 3.12 / Windows 11）。
  增量对账：771（0.6.0a5）→ +7（config 回退）+26（GUI）= 804。

## [0.6.0a5] - 2026-11-19 — Module B Phase 7 收尾 + P6 遗留补齐

### 新增（Phase 7：统一汇总与 OG 衔接）

- **`homology/summary/` 新包**（`readers.py` / `aggregate.py` / `og_bridge.py` /
  `report.py` / `workflow.py`）：只读汇总 Pathway / B1 / B2 三路**既有产物**，
  不重跑任何外部工具、不改写命中数值。
  * `readers.detect_mode()` 按「报告文件 + `module` 字段」识别来源类型，
    文件名与 `module` 不符时拒绝，不靠猜文件名；
  * 统一长表 = 任务书 13 列 + Pfam 5 列 + RBH 3 列 + 诊断列 + 溯源列；
    Pathway 的 `best_gene_id` / `best_ref_id` / `rbh_class` 对齐到
    `Forward_Best_Hit` / `Reverse_Best_Hit` / `RBH_Status`，
    `Subject_Coverage` 留空（outfmt-6 没有 subject coverage，不编造）；
  * 汇总层只做**字段对齐与溯源**：不改 `Homology_Class`、不筛阈值、
    不去重、不跨算法合并。
- **5 类交付物**（`aggregate.py`）：统一长表 TSV、按物种拆分 TSV、
  合并/按物种 FASTA、`Gene_ID` 映射表、家族矩阵（长表 + 宽表）。
  * 家族矩阵行键含 `(Family_ID, Source_Mode)`：B1 的 `Reference_ID` 与
    B2 的 `Pfam_ID` 语义不同，**不跨模式合并**；值为该物种该家族的唯一蛋白数；
  * 汇总 FASTA 按「每个 run 只贡献它自己在该物种下的 ID」取序列，
    避免不同物种复用同一批蛋白 ID 时串味（演示数据实测曾误报序列冲突）。
- **OG 衔接统一接口**（`og_bridge.py`）：`homology-og-input/1`，
  输出 `og_input/`（`members` / `matrix_long` / `matrix_wide` / `id_map` /
  `fasta_by_species` / `provenance` / manifest）。
  * `members` **恒排除** Pathway 严格 RBH（任务书第七节）；
  * 家族矩阵默认也排除 Pathway，只有显式 `--include-pathway-in-matrix`
    才纳入，且仍保留 `Source_Mode`；
  * `excluded_modes`（矩阵排除）与 `members_excluded_modes`（members 恒排除）
    分开记，避免 manifest 自相矛盾。
- **报告**：`homology_summary.json` + 自包含 `homology_summary.html`
  （不引外部 CSS/JS/字体，双击可看），记录每次运行的工具版本、参数、
  阈值、告警、5 类交付物与 OG 契约校验结果。
- **CLI `homology summarize`**：`--run 名称=路径`（可重复）、
  `--species 运行名=物种名`、`--mapping 运行名=映射表路径`、
  `--output`、`--family-name`、`--include-pathway-in-matrix`。
  物种名/映射不靠目录名猜测。
- **确定性**：拼接按 `--run` 给定顺序、运行内按原表顺序，关键 TSV 逐字节可复现
  （`test_summary.py` / `test_summary_cli.py` 各断言两次运行结果相同）。
- **测试**：`test_summary.py`（36 项）+ `test_summary_cli.py`（9 项），合计 **45 项**；
  夹具 `tests/test_homology/fixtures/summary_real/` 复制此前真实演示产物
  （真实 `blastp` / `hmmsearch` 结果），不伪造任何命中数值。

### 新增（P6 遗留尾巴补齐）

- **`sv/gff.py::gene_sv_overlap()`**：原 `NotImplementedError` 占位换成完整实现，
  与 R `syri_gene_sv_overlap()` 对齐，返回
  `summary / detail / n_found / n_missing / missing`；同一 SV 同时命中
  Gene body 与 Promoter 时合并为 `Gene body + Promoter`，`n_SV` 按唯一 SV 计数。
  复用 `_overlap_pairs()` / `promoter_intervals()`，与 `annotate_sv` 不分叉。
- **R 黄金值**：`tests/golden/make_golden_gene_overlap.R` +
  `gene_overlap.json`（5 命中 / 1 缺失 / summary 5 行 / detail 8 行），
  `test_gene_overlap_golden.py`（**16 项**）逐字段比对（含空输入、缺列、
  NA 坐标、自定义 `upstream`、`start=1` 的 + 链基因无启动子）。
  脚本里显式 `library(data.table)`：R 原函数内部直接用 `uniqueN()` / `foverlaps()`，
  生产环境由 `global.R` attach，单 source 时会找不到 —— 未改动 R 项目任何文件。
- **`visualization/syri_plots.py`**：补齐 `R/syri_plot.R` 三个未挂界面的图
  （`class_composition` / `chr_distribution` / `type_heatmap`）与三处「只做一半」
  的分支（`type_stack` 的 `percent` / `dodge_log`、`region_by_type` 的 `percent`）。
  一律「`xxx_data()` 只算、`plot_xxx()` 只画」，数据层可单测。
  `dodge_log` 用分组柱 + log10 y 轴（堆叠与对数轴互斥）。
- **`visualization/stats.py::plot_density(facet=True)`**：改为真正按 `Sample`
  创建子图（此前只改图例文字、没建 axes）；`facet=False` 保持原行为。
- **测试**：`test_syri_plots.py`（**39 项**，含绘图函数返回 figure 的冒烟测试）。

### 变更（薄封装与文档）

- `pangenome/family.py` 由 643 行实现改为**兼容薄封装**，实现迁到
  `homology/family/og_family.py`（用户决策 4：`homology/family` 替代
  `pangenome/family`，后者保留兼容并保持 P6 黄金测试）。
  `__all__` 与实现逐字一致，`__getattr__` / `__dir__` 兜底历史私有名；
  兼容层源码不含任何算法实现。
  `test_family_compat.py`（**7 项**）守门：导出对象同一性、历史私有名可访问、
  兼容路径与实现路径 `classify()` 结果一致、薄封装不含 `def classify(` 等痕迹。
- `docs/R_TO_PYTHON_MAPPING.md`：第 7 节从**编造的** `syri_scan_plot_*`
  改为按 `R/syri_plot.R` 源码逐个列出的真实函数名；第 2 节
  `syri_gene_sv_overlap` 标为 P6 ✅ 并注明 R 黄金值 `gene_overlap.json`。
- `docs/MODULE_B.md` / `docs/DECISIONS.md` / 本文件同步收尾；版本
  `0.6.0a4` → `0.6.0a5`。

### 全量回归

**771 passed, 1 skipped**（最终状态重跑 3 分 30 秒，Windows / Python 3.12，退出码 0）。
唯一 skip 是 `test_pfam_cli.py` 的「工具缺失」场景：本机 PATH 上始终有
`hmmsearch`，无法构造该场景 —— 不是失败，也不退回模拟数据。

数字对账：基线 664 → Phase 7 后 709（+45）→ 薄封装与 P6 尾巴后
771（+7 compat +16 gene_overlap +39 syri_plots = +62），增量与新增用例数逐项吻合。

## [0.6.0a4] - 2026-11-19 — Module B Phase 6：B2 Pfam HMM 检索

### 新增

- **`homology/family/hmm_model.py`**：HMMER3 文本模型解析。
  * 按 `//` 分块流式解析 `NAME/ACC/DESC/LENG/ALPH/NSEQ/GA`，2 万模型的
    Pfam 全库也不会整体读进内存；
  * `GA` 行解析成 `(序列 GA, domain GA)`，只写一个时两者取同值（旧模型写法）；
  * `validate_hmm()` 拦「一定跑不对」的输入：非 `HMMER3/f`、无 `//`、
    无 NAME、`LENG<=0`、非氨基酸模型。
- **`homology/family/domtblout.py`**：`--domtblout` / `--tblout` 解析与聚合。
  * 22 / 18 固定列，列数不足或坐标非法按行丢弃并计数；
  * `interval_union()` 闭区间并集（相邻/重叠都合并）；
  * `add_domain_coverage()` 两个分母各用各的（模型长度 / 蛋白长度）；
  * `build_sequence_hits()` 以 tblout 为准、domtblout 补 domain 聚合，
    tblout 缺列时用 domtblout 兜底，零命中时模型长度从 HMM 元数据补。
- **`homology/family/domain_filter.py`**：显著性 × 完整度分级。
  `high_confidence` / `partial_domain` / `low_confidence`；`PfamParams`
  逐项校验并生成带 `enabled` 的报告结构；`ga_applied=True` 时显著性由 GA
  接管，不再用 E-value 二次筛。
- **`homology/family/pfam_search.py`**：B2 编排。
  * 模型 × 物种两重循环，每个组合一次 `hmmsearch`；
  * GA 策略 `auto` / `require` / `ignore`，混合模型整份退回 E-value 并告警；
  * 统一 13 列 + Pfam 5 列 + `Evidence_Level` / `Significant`；
  * `Identity` 留空（HMM 没有 identity，不拿 coverage 顶替）；
  * domain 级表保留全部 domain，`Domain_Start/End` 取最佳 domain。
- **`homology/family/pfam_report.py`**：JSON + 自包含 HTML（模型与 GA 状态、
  每组合检索过程、partial_domain 计数、参数与阈值）。
- **`integrations/hmmer.py`**：`hmmsearch` 调用。
  * 专用版本提取（`-h` 首行是描述，版本在第二行）；
  * `--cut_ga` 与 `-E/--domE` 自动二选一（HMMER 认为互斥）；
  * 默认 `--noali`（比对段落能让 stdout 涨到上百 MB，且结果表用不到）；
  * 输出走 `cwd + 纯文件名`，并对 Windows 写盘限制给出可操作提示。
- **CLI `homology family-pfam`**：`--model`（可重复）、`--target` / `--mapping`
  （可重复，`名称=路径`）、`--ga-policy`、显著性/覆盖度/报告阈值全套参数。
- 输出：`family_members.tsv`、`domain_annotation.tsv`、`family_summary.tsv`、
  `family_members.fasta`、`by_species/`、`pfam_report.{json,html}`。
- **测试**：`test_pfam_search.py`（53 项）+ `test_pfam_cli.py`（15 项），
  含 R 版 `hf_build_hits()` / `hf_classify()` 的**逐字段黄金值**与真实
  `hmmsearch 3.4` 端到端。
- **黄金值脚本**：`tests/golden/make_golden_hmmer.R` + 真实 HMMER 输出夹具
  （`Pkinase` PF00069.32、多 domain 样本、零命中样本）。

### 变更

- `homology doctor` 改为复用 `blast.status()` / `hmmer.status()`，修复
  「doctor 报 3.2.1、实际跑 3.4」的顺序不一致；补上 `hmmbuild` / `hmmstat`，
  并把 HMMER 版本从「banner 首行描述」改为真实版本号。
- 版本 `0.6.0a3` → `0.6.0a4`。

## [0.6.0a3] - 2026-11-19 — Module B Phase 5：B1 序列家族检索

### 新增

- **`homology/family/sequence_search.py`**：基于序列的基因家族鉴定（B1）。
  * 单向 `blastp`（参考家族 → 目标蛋白组），**不做反向比对、不做 RBH**
    —— 任务书 B1 明确「此模式不能只保留 RBH」，家族扩张产生的旁系同源
    每一条都是成员；
  * 多物种：`--target` 可重复，每个物种独立建库比对，再合并汇总；
  * 统一字段严格按任务书第五节（13 列），额外加一列 `Reference_Rank`
    （纯正向统计，只标不筛）；
  * 阈值 `min_identity` / `min_qcov` / `min_scov` 与 `evalue` 分层记录，
    0 表示显式不启用；`Subject_Coverage` 由 `length/slen×100` 自算，
    `slen=0` 给 NaN 而非 100；
  * 空结果也写表头，报告不崩。
- **`homology/family/family_report.py`**：JSON + 自包含 HTML
  （参数、阈值启用状态、BLAST 版本、每物种「原始/去重/筛掉/保留」全链路计数）。
- **`homology/fasta.py`**：FASTA 读取 / 校验 / 子集抽取，`pathway` 与
  `family` 共用。`check_fasta` 新增 `min_records`（参考集至少几条）。
- **CLI `homology family-sequence`**：`--reference`、`--target`（可重复，
  支持 `名称=路径`）、`--mapping`、`--family-name` 与全部阈值参数。
- 输出：`family_members.tsv`、`family_summary.tsv`、`family_members.fasta`、
  `by_species/<species>.family.fasta`、`family_report.{json,html}`。

### 变更

- `pathway/blast_runner.py` 与 `pathway/reciprocal_blast.py` 的
  `fasta_ids` / `check_fasta` / `subset_fasta` / `safe_tag` 改为从
  `homology/fasta.py` re-export，调用方零改动（pathway 87 项测试全绿）。

### 测试

- `tests/test_homology/test_family_search.py`（23 项）：阈值、去重、
  排名确定性（打乱 5 次逐字相同）、映射表、汇总 —— 全部用构造表。
- `tests/test_homology/test_family_sequence_cli.py`（27 项）：
  **真实 `blastp 2.12.0`** 端到端 + CLI 参数校验。核心断言
  `test_paralogs_are_kept`：4 参考 × 24 目标 → 96 条关系、92 行 `rank>1`
  **全部保留**，任何人偷偷加 RBH 过滤都会立刻失败。
- 全量 **597 项通过**（3 分 32 秒）。

### 注

B1 没有 R 黄金值：R 项目的 `mode="family"` 走的是「MAFFT → hmmbuild →
hmmsearch」，与「BLAST 序列检索」不是同一算法，不能互相当基准。
详见 `docs/DECISIONS.md` 2026-11-19 Phase 5 一节。

---

## [0.6.0a2] - 2026-11-19 — Module B Phase 4：BLAST 正反向比对与 RBH 三分类

### 新增（基础设施）

- `core/process.py`：外部可执行文件的统一调用层。
  * `resolve_tool()` 同时支持「环境变量指向文件」与「指向目录」两种语义
    （BLAST+ 装在非 PATH 目录时用户给完整路径最省事）；
  * `run()` 默认 `check=True`，非零返回码抛 `ExternalToolError`，
    超时抛 `ToolTimeoutError`（进程已 kill），完整 stdout+stderr 落盘、
    内存只留尾部 40 行；
  * `ToolSpec` 惰性求版本、`probe_all()` 批量体检（`doctor` 用，永不抛）。
- `core/exceptions.py` 新增 `ExternalToolError`（带 `cmd`/`returncode`/`stderr_tail`
  与 `detail()` 多行渲染）、`ToolNotFoundError`、`ToolTimeoutError`。

### 新增（BLAST 集成）

- `integrations/blast.py`：`blastp` / `makeblastdb` 的探测、建库、比对、解析。
  * 输出列固定为 `BLAST_COLS`（10 列 `-outfmt 6`），`read_table()` 对列数不符
    的行报 `ParseError` 并给出行号；
  * `-max_hsps` **显式给 1**：BLAST 默认 0 是「不限制」，实测 192 个
    query-subject 对会输出 959 行（最多一对 13 个 HSP）；
  * 三种「空」严格区分：文件不存在（抛错）／零行（合法无命中）／列数不对（抛错）。
  * 本模块**不做 RBH 判定**，判定在 `homology/pathway/rbh.py`。

### 新增（通路同源鉴定）

- `homology/pathway/rbh.py`：三分类判定，纯函数、零外部依赖。
  * `strict`（双向互为最佳）／`candidate`（带原因）／`unresolved`（参考无正向命中）；
  * `candidate_reason` 四值：`not_best_in_ref` / `not_best_in_target` /
    `not_best_both` / `no_reverse_hit` —— 最后一类是**流程问题**，
    与「真实的旁系同源」必须分开报；
  * tie-break 写死 `bitscore 降序 → evalue 升序 → ID 码位序`，
    `test_result_independent_of_input_row_order` 打乱输入 5 次断言结果逐字相同；
  * 附加阈值在**取最佳之后**过滤（写反会用阈值伪造出 strict）；
  * **不复用** `pangenome.family` 的 `strict/family/forward_only` 口径（家族级放宽，
    语义不同），两者独立实现。
- `homology/pathway/blast_runner.py`：建库 + 单向比对 + FASTA 预检。
  `check_fasta()` 拒绝重复 ID（BLAST 库里同名记录会让「r 的最佳是哪一条」
  无法回答），报错列前 5 个并明确不做自动改名。
- `homology/pathway/reciprocal_blast.py`：正反向编排 + 落盘 + 报告。
  反向默认**只比对正向命中过的基因**（`rev_on_all=True` 可切全量）——
  严格 RBH 的判定对象就是正向表里的每一对，结论不损失，行数降两个数量级。
- 输出：`hits.tsv`（一行一个关系 + 三分类 + 原因）、`gene_summary.tsv`
  （一行一个基因取最高等级）、`pathway_report.json`（参数 / 工具版本 /
  统计 / 原因分布 / 各方向的命令与日志路径）。

### 新增（CLI）

- `homology pathway`（`--ref/--target/--evalue/--max-target-seqs/--threads/
  --min-identity/--min-qcov/--rev-on-all/--keep-blast/--timeout`）。
- `homology doctor`：`blastp` / `makeblastdb` / `diamond` / `hmmsearch` /
  `hmmpress` 的可用性与版本，缺失时给出环境变量配置方式。

### 测试

- `tests/test_core/test_process.py`（21 项）：路径解析三种语义、超时、
  返回码、日志落盘（失败时也写）、cwd/env/stdin、`probe_all` 不抛。
- `tests/test_homology/test_rbh.py`（26 项）：三分类、四种原因、tie-break
  三种关键字、输入顺序无关、阈值不改变最佳、多 HSP 去重、空输入、多对多开关。
- `tests/test_homology/test_pathway_cli.py`（19 项）：**真实 `blastp 2.12.0`**
  端到端（8 参考 × 24 目标 = 192 对，`strict 6 / candidate 186 / unresolved 0`），
  报告字段、CLI、工具缺失提示。`blastp` 不可用时 `skip`，**不退回模拟数据**。

全量 **547 项通过**（原 481 + 新增 66）。

### 顺带修正

- `RbhStats.as_dict()` 用 `__dict__` 会因 `slots=True` 报 `AttributeError`，
  改用 `dataclasses.fields`。
- 判定优先级：`no_reverse_hit` 先于 `not_best_both` 判断 —— 否则「反向根本没跑
  这个基因」会被误报成「两个方向的最佳都不对」，用户查不到流程问题。
- `unresolved` 的判定来源从「结果表的 ref_id」改为「过滤后正向表的 qseqid」：
  `many_to_many=False` 裁掉的关系，其参考蛋白明明有正向命中，不该被记成无命中。

---

## [0.6.0a1] - 2026-11-18 — Phase 6：基因结构投影 + 泛基因组输入层

### 新增（基因结构投影）

- `sv/query.py` 新增 `gene_exons()`（外显子按 **≤5 bp** 合并：`gap = start[i] − cummax(end)[i−1]`，
  链式传递）、`gene_structure()`（外显子经 AL 块**仿射投影**到各材料坐标）以及三个投影
  辅助 `union_len()`（**并集**长度，不是求和）、`map_query()`（先到先得，只填空位）、
  `absent_reason()`（`NOTAL` / `NOTAL + INVDP` / `no aligned block` / `no record`）；
  另加 `collate()` 明确 R 的 locale 排序口径。
- `visualization/genome.py` 新增 `pick_divergent()`（`score = |log ratio| + 0.5·(100−cov)/100`，
  同分按 **C 序** tie-break）、`structure_n_rows()`、`structure_geometry()`（只算坐标）、
  `plot_gene_structure()`（只画）。结构图含正向/倒位两种梯形带、缺失虚框、比例尺、
  两行 y 轴标签与易位标签。
- CLI 新增 `plot structure`（`--gene/--flank/--samples/--diff-min/--max-rows`，可导 CSV）。

### 新增（泛基因组）

- `pangenome/io.py`：`read_delim_safe`（分隔符嗅探、表头判定、`NA` 口径可配）、
  `to_numeric`、`df_to_matrix`、`load_gene_count`（先剔 `Total`）、`load_og_matrix`、
  `load_trait_table`、`derive_og_matrix`（列取交集、剔全 0 行）。
- `pangenome/og.py`：`classify_occupancy`（五类自上而下先到先得）、`pan_classification`、
  `class_summary`（恒 5 行）、`per_genome_class_counts`、`pan_accumulation`、
  `summarise_curve`、`curve_to_long`。
- `pangenome/association.py`：`multi_state_spearman`、`two_state_ttest`、`two_state_plot_data`、
  `single_og_table`，以及无 scipy 依赖的 t 分布（Lentz 连分式求正则化不完全 Beta）与
  BH 校正。
- `pangenome/fasta.py`：FASTA 读写、蛋白/核酸判定、参考蛋白校验、`validate_fasta`
  深度扫描（**header 粘连硬拒绝**、字符集、长度分布、规模上限）、批量 `validate_inputs`、
  耗时外推、可上屏报告、输入清单。
- `pangenome/rbh.py`：`pair_index`（combn 顺序）、`cluster_pairs`（最小标号传播，
  单成员组不计入 OG，组内按物种首见顺序 + 基因名、组间按大小 + 首元素）。
- `pangenome/orthofinder.py`：结果目录定位、`Orthogroups.tsv` / `GeneCount` / 未分配 /
  HOG 旁路解析、计数矩阵、官方计数**逐格交叉校验**、OrthoFinder 同构目录写出、
  三表主转换（含 `trait_template.txt` 空模板与 `orthogroup_members.tsv` 无损旁路）。
- `pangenome/diamond.py`：`run_rbh` 编排（物种对展开、进度/取消、失败对按 `A × B` 记账、
  全部失败报错、去重），比对器以 `runner` 注入。
- `pangenome/family.py`：参考家族锚定的 RBH（`classify` / `summary` / `matrix` /
  `methods` / `write` / `params` / `read_results` / `compute`），默认**多对多**、
  `family` 口径、正向全命中 + 反向唯一最佳，比对器以 `aligner` 注入。

### 与 R 版的对齐证据

| 对象 | 规模 | 比对方式 | 结果 |
|---|---|---|---|
| 结构投影纯函数（`union_len`/`map_query`/`absent_reason`/`exon_merge`） | 6 + 5 + 6 + 5 组 | 逐值（含重叠块先到先得、gap=5 合并 / gap=6 断开） | 全等 |
| 结构中间表（8 个基因） | 如 `BnaC03G0029800ZS` 32 外显子 / 307 片段 / 178 缺失 / 15 材料 | `info`/`window`/`exons`/`pieces`/`absent`/`stats` 逐表 md5 | 全等 |
| 选样与行数（`pick_divergent`/`structure_n_rows`） | 8 基因 × 2 情形 | 逐值 | 全等 |
| 结构图**图层**（两种情形） | `GeomPolygon#1/#2`、`GeomSegment#1/#2`、`GeomInteractiveRect#1/#2/#3`、`GeomLabel#1`、`GeomText#1/#2` | 每层 n/cols/md5（值取自 `p$layers[[i]]$data`） | 全等 |
| t 分布 | 8 个 df × 12 个分位 + Welch `df=7.83` | `%.12g` 双尾与 cdf | 全等 |
| 五类划分 | 4 个 n × 2 softcore × 5 shell_min | 逐值 | 全等 |
| 分类表 / 汇总 / 每基因组计数 | 6 OG × 4 基因组 | 整表 md5 | 全等 |
| 读表与派生（`io`） | 5 组夹具（含 NA、全 0 行、逗号/分号分隔） | 整表 md5 | 全等 |
| Core–Pan 曲线 | 4 次置换 × 3 基因组 | `summarise_curve` / `curve_to_long` md5 | 全等（置换序列本身不同，见 DECISIONS） |
| 关联统计 | 8 OG × 6 基因组 × 3 性状，`none`/`BH` 两种 | 整表 md5（`%.8g`） | 全等 |
| FASTA 校验 | 11 个夹具（粘连/重复/核酸/非法字符/空序列/无 header/首行非 header…） | 15 个字段 + 错误与提示逐条 | 全等（文案里字符排列顺序除外） |
| RBH 聚类 | 6 个图（含需多轮传播的链、键对不上的边、空输入） | 组数/组内顺序/未分配 | 全等 |
| OrthoFinder 写出 | 3 种情形（正常 / 0 个 OG / 1 个 OG） | 逐文件逐字节（CRLF 归一化） | 全等 |
| OrthoFinder 导入 | 定位 4 情形 + 解析 + HOG 3 情形 + 交叉校验 4 情形 + 主转换 3 情形 | 逐字段 + 输出文件逐字节 | 全等 |
| 参考家族判定 | 5 组参数（family/strict/一对一/两条过滤/全被过滤） | 整表 md5 + `n_filtered` | 全等 |
| 参考家族汇总/矩阵/写法 | 2 基因组 × 3 参考蛋白 | 整表 md5 + `METHODS.txt` 全文 + 写出目录逐文件 | 全等 |

### 三处必须解释清楚的口径

- **`p.adjust(p,"BH")` 的 `n` 是「非 NA 个数」**：R 的签名写 `n = length(p)`，但那是
  惰性默认参数，真正求值在 `stopifnot(n >= lp)` —— 此时 `p` 已被剔掉 NA。6 个值里
  1 个 NA 时倍数是 `5/5,5/4,...`。按总长度写，整列 `P_adj` 都会偏。
- **同一份数据里三套排序**：`sort()`/`order()` 走 locale（大小写不敏感）、
  `data.table::setorder()` 走 C 序、`DT[order(-score, sample)]` 被优化成 `forder` 也是
  C 序。`pick_divergent` 的同分 tie-break 属于最后一种，写成 locale 序 md5 就变。
- **外显子矩形的宽是 `end − start`，不是 `len`**：`len = end − start + 1`（含端点），
  但图上 `xmin = x1, xmax = x1 + w`，`w = x2 − x1`。`len=101` 的外显子宽 100。

### 外部比对器的处理

`run_rbh`（全对全）与 `family.compute`（参考家族）在 R 版里都落到
`orthologr::orthologs()` + DIAMOND 二进制。Python 侧把**比对器做成注入点**，
编排层（物种对展开、进度/取消时序、失败记账、全部失败判定、去重、写出）逐条照搬；
未注入时明确抛错，不返回空表假装成功。纯逻辑部分全部有 R 黄金值。

### 暂缓（明确不做，不写占位）

`R/og_task.R` 的远端引擎 HTTP 客户端（依赖线上服务，无从本地对账）、本地任务后台托管
（与 GUI 任务队列一起设计）、`pan_accumulation` 的逐点数值（置换序列本来就不同）。
详见 `docs/DECISIONS.md`「P6 暂缓项」。

## [0.5.0a1] - 2026-11-18 — Phase 5：图形与自检

### 新增

- `visualization/layout.py`：`.syri_theme()` 的 matplotlib 版（标题左对齐、极浅网格、
  45° 轴标签）、四大类/20 类 SV/基因区域三套配色、`fmt_num`（R `format(big.mark=",")`
  口径，7 位有效数字）、`nice_len`（1/2/5×10^k 比例尺）、`pick_labels`（单行标签防重叠）、
  `facet_height` / `facet_pick`（分面预算）、`chr_levels` / `sample_order`。
- `visualization/genome.py`：看板五图（共享分布、大类构成、类型构成、染色体热图、
  长度箱线）、基因窗口两图（每样本计数、区域分布）、INS/DEL **真实比例轨道**
  （`insdel_geometry()` 负责算坐标与标注取舍，`plot_insdel_track()` 只画）。
- `visualization/heatmap.py`：`matrix_grid()`（含行数预算的完整 0/1 网格）与
  `plot_presence_matrix()`（矩阵热图，多基因分面、共享 x 轴）、`plot_type_heatmap()`。
- `visualization/stats.py`：`bw_nrd0` / `kde_gaussian` / `length_density_data` /
  `plot_density` —— 密度「数据」与「图」分开，`--csv` 导的就是图上那份数据。
- `visualization/export.py`：`save_figure()`（SVG/PNG/PDF，文字保持可编辑）、
  `save_placeholder()`（无数据也出图而不是报错）、`save_table()`（UTF-8 BOM）。
- `integrations/probe.py`：外部可执行文件探测与版本读取；`integrations/diamond.py`
  从空壳变成真实实现（`locate()` / `version()` / `status()`，候选顺序对齐 `.og_diamond_find`）。
- CLI 新增 `plot` 子命令组：`dashboard` / `gene` / `insdel` / `density`；
  以及 `doctor`（依赖、库结构、注释、外部工具、字体、输出目录，有 FAIL 时退 1）。
- 测试 267 项：新增 65 项 —— 绘图单测 31、CLI 接线 14、黄金比对 20。

### 与 R 版的对齐证据

| 对象 | 规模 | 比对方式 | 结果 |
|---|---|---|---|
| 版式标量（`fmt_num`/`nice_len`/`pick_labels`/`facet_height`/`facet_pick`/`chr_levels`/`sample_order`） | 16 + 15 + 4 组 + 20 + 5 组 + 5 + 15 样本 | 逐值 | 全等 |
| INS/DEL 轨道几何（分发库） | 21 事件 / 15 泳道 | `x1`/`x2`/`w_px`/`centre_px`/`lab`/`lab_px`/`lab_rank`/`show_lab`/`tip`/`y` 逐值 | 全等 |
| INS/DEL 轨道几何（全量库） | 724 事件 | 同上 | 全等 |
| 存在/缺失矩阵绘图网格（分发库） | 495 格 | 逐格 0/1 md5 + 样本列序 | 全等 |
| 存在/缺失矩阵绘图网格（全量库，403 簇触发 120 行预算） | 1,860 格 | 同上 | 全等 |
| 长度密度曲线 | 2 类 × 2 样本 × 512 点 | 抽样 32 点/曲线，绝对差 ≤ 峰值 0.03%、峰值附近相对差 < 0.5% | 一致（见下） |

**密度曲线不做 md5**：R 的 `stats::density()` 走 FFT 分箱近似，Python 用直接核求和，
同带宽同网格下两者在长尾处的相对差可达 1%，但绝对值 ≤ 峰的 0.03%。这条差异写进了
`docs/DECISIONS.md`，测试按「绝对值 + 峰值附近相对差」双阈值比对，而不是放宽到
一个含糊的相对容差。

### 三处必须解释清楚的口径

- **两种泳道排序**：`.gb_sample_order()` 只按总数降序（同数保持表里原顺序，data.table
  的 `order` 是稳定的）；INS/DEL 轨道的泳道用的是 `order(-n, 样本名)`，同数按名字。
  R 版本身就有这两套，不能统一。
- **`bw.nrd0` 里的 1.34**：R 源码写的是 `IQR(x)/1.34`（不是 2·qnorm(0.75)=1.349）。
  差 0.7% 会让整条密度曲线的高度跟着偏 0.7% —— 一开始按 1.349 写，实测就对不上。
- **按 样本×类型 分别连线**：R 版 `geom_line(aes(colour = Type))` 会把 15 个样本的点
  按 Type 串成一条线，画面上是 10 bp 附近的锯齿。Python 改为每个 样本×类型 一条线、
  同色，属于**有意改进**（不改变任何数值）。

### 图形渲染的比对边界

R 用 ggplot2、这里用 matplotlib，字体度量与布局引擎不同，**不做逐像素比对**；
比对的是「图背后每个看得见的数字」：泳道顺序、事件条的真实宽度、标注取舍、
行的顺序与截断、矩阵每一格的有无。可复现的三条人工核对项：`plot dashboard` 五图、
`plot insdel` 的 IGV 式比例尺、`plot density` 的图例 n 值与 CSV 行数一致。

## [0.4.0a1] - 2026-11-18 — Phase 4：基因查询 + 存在/缺失矩阵

### 新增

- `sv/query.py`：`lookup_gene` / `gene_info` / `search_gene` / `query_gene` / `query_genes` /
  `gene_segments` / `gene_insdel` / `sharing_hist` / `shared_sv` / `dashboard` /
  `overlap_indices` / `sample_names`。逐条对应 `R/query.R`，包括三处最容易写歪的地方：
  - `gene_info()` 的特征计数是**完全落在基因内**（`start >= / end <=`），窗口取 SV 是**相交**；
  - `n_samples` 只在**这批 hits 内**按 `(chr,start,end,type,len)` 精确相等数样本数；
  - 区域判定由低到高覆盖：Flank → Intron → 3'UTR → 5'UTR → CDS。
- `sv/matrix.py`：`build_presence_matrix()`（单链聚类 + 并查集，100/100 容差）、
  `matrix_wide()`（0/1 宽表，**不按 120 行截断**）、`focus_gene()`（下拉回退）、
  `view_rows()`（画图行序与截断，P5 直接用）。
- `core/io.py`：`write_csv()`（UTF-8 BOM + LF，与 R 的 `fwrite(bom=TRUE)` 对齐）。
- CLI 新增 `query-gene`（命中明细/区域构成/每样本计数/CSV）与 `matrix`
  （`merged` 池化视图 / `gene` 单基因视图、容差可调、`--csv` 导出完整 0/1 矩阵）。
- 测试 202 项：新增 36 项 —— 查询单测 13、矩阵单测 12、CLI 接线 8、黄金比对 3。

### 与 R 版的对齐证据

| 对象 | 规模 | 比对方式 | 结果 |
|---|---|---|---|
| 基因查询（分发库，5 个基因含零命中/不存在） | 25 + 22 + 21 条命中 | 命中/汇总/区域逐行 md5 | 全等 |
| 矩阵（分发库，3 基因） | 33 簇 / 36 簇（容差 0） | `svs`/`mat`/宽表（含按基因）md5 | 全等 |
| 基因查询（全量库，3 个基因，flank 5 kb） | 791 / 422 / 578 条命中 | 同上 | 全等 |
| 矩阵（全量库） | 403 簇 / 1,429 簇（容差 0） | `svs`/`mat`/宽表（含按基因）md5 | 全等 |
| 基因片段 + INS/DEL 轨道 | 34 段 / 21 事件（阈值 0 与 100） | `segments`/`events`/`window`/`n_all` md5 | 全等 |

性能：全量库单基因查询 0.25 s（791 条命中）、3 基因矩阵 0.07 s（403 簇）、
`matrix` 端到端 2.2 s（含建库外全部计算与 CSV 落盘）。

### 刻意的口径选择（R 版没写死，必须选一个并留下理由）

- **样本名排序**：`all_samples`（画图 x 轴、网格列序）用**大小写不敏感**排序，
  与 R 的 `sort()` 在 UTF-8 locale 下的结果一致（实测 15 个真实样本名完全相同）；
  Python 默认的字节序会把 `EXpress617`/`HTR001`/`NY` 全排到 `darmor` 前面，
  既不像 R 界面也不符合直觉。
- **宽表列序**：`matrix_wide()` 按**字符码位**排序，对齐 R 的 `dcast()`（它不按传入顺序）。
  于是「图按 all_samples 排、表/CSV 按 dcast 排」这两套顺序与 R 版完全一致 ——
  R 版本身就是两套，不是这里引入的。

### 与 R 版的有意差异（不影响数字）

- `build_presence_matrix()` 在 `hits` 缺 `Gene` 列时会要求显式传 `gene`，而不是静默产出
  一个没有基因维度的错误矩阵；
- `matrix` 命令屏幕默认给「行 + 携带样本」紧凑视图（16 个样本列在 80 列终端里会把表头
  压成 0 宽度），逐格 0/1 用 `--grid` 看；导出的 CSV 始终是完整矩阵。

## [0.3.0a1] - 2026-11-18 — Phase 3：GFF 解析 + 区域注释 + 索引构建

### 新增

- `sv/gff.py`：`read_gff()`（GFF3/GTF 双语法）、`normalize_feature()`、`parse_attributes()`、
  `promoter_intervals()`、`annotate_sv()`、`region_summary()`、`parse_gene_ids()`。
  - 属性键是**列级**选取（先挑键再解析全部行），与 R 版 `.syri_gff_attr()` 一致；
  - 泛化 `UTR` 按链拆分 5'/3'，落在基因外无法判断方向的归 3'；
  - 启动子带链：+ 链 `[start-up, start-1]`、- 链 `[end+1, end+up]`，起点为 1 的 + 链基因
    因 `start > end` 被丢弃（全库 4 个）；
  - 区域优先级用「由低到高依次覆盖」实现：CDS > 5'UTR > 3'UTR > 内含子 > 启动子 > 基因间。
- `sv/index.py`：`build_index()`。11 张表 DDL 逐字照抄 R 版；6 个普通索引 + 共享表 2 个；
  `sv_shared` 用 CTAS（`COUNT(DISTINCT sample) >= 2`），私有数由「有坐标数 − 共享贡献」反推。
- `core/project.py`：`find_gff()`（目录内唯一注释，多份直接报错）、`Project`。
- `sv/parser.py`：新增 `iter_sv_table()` / `iter_detail()` 分块读取（`read_sv_table` 改为其薄封装）。
- CLI 新增 `gff-info`（注释体检）与 `build-db`（进度条、`--edition` / `--keep-snp` /
  `--no-gff` / `--force` / `--chunk-rows`）。
- 测试：166 项（新增 GFF 小样本、注释优先级、建库聚合、覆盖保护、三组黄金比对、
  `compare_db.py` 的正反用例）。

### 与 R 版的对齐证据

| 对象 | 规模 | 比对方式 | 结果 |
|---|---|---|---|
| GFF 解析 | 1,326,351 特征行 / 100,919 基因 / 526,075 CDS | genes/cds/utr5/utr3/启动子 五表逐行 md5 | 5/5 完全相同 |
| 区域注释 | 3,144,085 条 SV（丢弃无坐标 6,509） | Region/Gene/TSS距离 逐行 md5 | 相同 |
| 建库（2 样本） | 2,131,514 条 SV / 170,660 明细 / 290,795 共享 | 12 张表逐行 md5 + meta 11 键 | 12/12 完全相同 |
| **建库（全量 15 样本）** | **32,471,912 条 SV / 1,578,598 明细 / 2,873,839 共享** | **12 张表逐行 md5 + 行数** | **12/12 完全相同** |

建库口径数字：`n_total=2,131,514`、`n_shared=290,795`、`n_distinct=1,824,987`、
`n_coord=2,115,782`、`n_snp=4,337,995` —— 与 R 版逐个相等。

性能：2 样本建库 **31.5 s**（R 23.8 s，1.32×）；**全量 15 样本 445.7 s / 3.83 GB**
（15 个 `.out` 共 6.6 GB）；GFF 解析 2.8 s；区域注释 45 s / 314 万条。
按 Q6（≤ R 版 2 倍）达标。

### 修复（写测试时发现，非 R 版问题）

- 区间配对返回的是「组内位置」而不是「全表行号」，当同一染色体的特征在表里不连续时
  （真实 GFF 里跨 scaffold 的行会交错），SV 会被记到别的基因上。已改为经
  `group.index` 映射；真实数据注释 md5 复验通过。
- `PRAGMA synchronous` 不能在事务内修改 → 建库收尾时先 COMMIT 再切 `NORMAL`。
- `db-info` 把 `demo_file`（**分发版**才有的遗留表，`build_index` 不建）报成「缺表」→
  改为可选表：缺了不算问题，存在时仍校验列名。
- `db-info` 的宽表清单漏掉 `cds` 与 `sv_detail`（被当成大表跳过却无人回填）→ 只跳过
  `sv` / `sv_shared`，这两张直接 `count(*)`（全量库上 +0.3 s）；结尾表数改为实际值。

### 与 R 版的有意差异（不影响任何数字）

- `build_index(overwrite=False)` 默认拒绝覆盖已有库（R 版直接 `unlink()` 重建）；
- `meta` 额外写 `edition` / `detail_types` / `syri_version` 三个键（R 版 11 个）；
- 建库分块读入（`chunk_rows`），峰值内存与样本数无关。

## [0.2.0a1] - 2026-11-18 — Phase 2：基础层 + SYRI 解析（与 R 版逐值对齐）

### 新增

- `docs/DECISIONS.md`：Q1–Q10 口径决策（含影响矩阵与变更流程）
  - Q1 保持 R 版扁平转录本口径；Q2 建库默认本地版全量（含 AL 块）；
  - Q6 性能目标：单文件扫描 ≤ 8 s、全量建库 ≤ 15 min（R 版约 7 min）；
  - Q7 黄金数据只读引用真实文件，快照只存聚合金标准 JSON；
  - Q10 在线版独有的「全部 SV 合并 / 单基因聚焦」纳入 Core（排在 P4.5）。
- `config.py`：`Settings` frozen dataclass + `PANVAR_*` / 兼容 `GB_*` 环境变量。
- `logging.py`：rich 控制台 + 文件双写、`--verbose` / `--quiet`、幂等配置。
- `core/models.py`：14 张表列名常量、meta 键、区域优先级，`SvRecord` / `GeneRecord` /
  `SvHit` / `Cluster` / `ScanResult` 数据对象。
- `core/database.py`：`mode=ro` + `PRAGMA query_only` 只读连接、schema/索引/meta 检查、
  `check_compatibility()`、`db_summary()`（大表行数用 meta 预聚合值，避免全量库卡住）。
- `sv/filter.py`：20 类词表与四类归属、`FilterSpec.where_clause()` / `is_active()`
  （保留「全选=未过滤」「len_min≤1 且无上限=未过滤」「始终 `chr IS NOT NULL`」三条规则）。
- `sv/parser.py`：`variant_length`（DEL/INS 按等位基因差、SNP=1、≤0→NA）、
  `read_slim` / `read_detail` / `read_lengths` / `read_positions` / `read_detail_filtered`、
  `scan_file`（by_type/by_class/by_chr/by_dup/len_summary）、`count_by_length` /
  `len_retained`、跨文件汇总（`bind_*` / `type_matrix` / `grand_totals`）、
  进程内缓存（键含 size+mtime，与 R 一致：`use_cache=False` 仍回写）。
- CLI 新增 `scan`（单文件/目录）与 `db-info`。
- 测试：99 个用例（长度口径、样本名、过滤规则、解析小样本、只读库、CLI、黄金比对）。

### 与 R 版的对齐证据（真实样本 `zs_HTR001syri.out`，267.6 MB）

| 指标 | R 版 | Python | 结果 |
|---|---|---|---|
| 原始记录 | 3,150,594 | 3,150,594 | 一致 |
| 分析记录（去 SNP） | 1,177,700 | 1,177,700 | 一致 |
| SNP 计数 | 1,972,894 | 1,972,894 | 一致 |
| 类型计数（19 类） | — | — | 逐类相等 |
| 染色体×类型分组 | 362 组 | 362 组 | 逐组相等 |
| 长度汇总（Min/Q1/Median/Q3/Max/TotalBp） | — | — | 逐类相等（分位相对误差 < 1e-9） |

黄金值：`tests/golden/zs_HTR001.scan.json`（由 `Rscript tests/golden/make_golden_scan.R` 生成）。

### 性能（同机实测）

- 单文件冷扫描 **6.1 s**（R 版含解释器启动约 2.4 s），命中缓存后 **< 5 ms**；
- 热点：`read_csv` 2.6 s、`variant_length` 1.5 s（已改为向量化；逐行实现会慢 3–4 倍）；
- `db-info` 在 268 MB 库上 **< 0.2 s**（大表行数读 meta，不做 `count(*)`）。

### 修复（开发期）

- `variant_length` 的标量广播只改了局部变量，导致数组长度与掩码不匹配 → 抽出 `_fit()` 显式广播；
- `scan_file` 对缺失路径抛 Windows `WinError 2` → 改为显式存在性检查，返回「文件不存在：…」；
- CLI 表格曾用 `len_summary or []`（DataFrame 真值判断抛 `ValueError`）→ 改为显式空判断；
- 终端宽表被截断成 `10,377…` → 长度列改量级缩写（bp/kb/Mb/Gb）并精简为 Min/Median/Max/TotalBp；
- `panvariome ... | head` 时 rich 在 Windows 上抛 `OSError(EINVAL)` 打出一屏 traceback
  → 关闭 legacy Windows 渲染（`legacy_windows=False`）并统一输出入口 `_out()` 吞掉管道关闭异常。

### 未决

- Phase 3 待做：GFF3 解析（Q1 扁平口径）、`build-db` 建库（Q2 全量默认、Q6 性能门禁）；
- `docs/MIGRATION_AUDIT.md` §9 其余问题（Q3/Q4/Q5/Q8/Q9）已按 `DECISIONS.md` 的默认值执行，
  若后续要改口径，先改决策文件再改代码。

## [0.1.0a1] - 2026-11-18 — Phase 1：审计与工程骨架

### 新增

- 独立工程 `PanVariome_Python`（与 R 版并存，未修改 R 项目任何文件）。
- `docs/MIGRATION_AUDIT.md`：真实源码审计报告
  - 24 个 R 文件 / 15,229 行 + 4 个根文件 / 1,988 行 的模块清单；
  - 核心函数输入输出（syri_io / syri_gff / gb_util / query / upload_index / gb_plot）；
  - SQLite 14 表 / 8 索引 / 18 个 meta 键的实测结构（只读打开原库核对）；
  - 模块依赖图、测试覆盖（本地版 17 个脚本 vs 在线版 6 个脚本）、迁移难度与顺序；
  - 10 个待决问题（Q1 转录本层级、Q2 库口径、Q6 建库性能等）。
- `docs/R_TO_PYTHON_MAPPING.md`：逐函数映射（含阶段与「不迁移」清单）+ 10 条黄金断言。
- 工程骨架：`pyproject.toml`（setuptools + src 布局）、包结构（core / sv / pangenome /
  integrations / visualization）、`panvariome` 控制台入口。
- `panvariome version`：打印版本、Python、SQLite、平台。

### 说明

- 除 `version` 外的 CLI 命令尚未注册，避免「看起来能用」。
- 各模块仅有文档字符串标注对应的 R 源文件与 `TODO(Phase N)`，无占位实现。

### 验证（2026-11-18 实测）

- 环境：Python 3.12.10 / pip 25.0.1 / SQLite 3.49.1（`py -3.12`，非默认 3.13）。
- `python -m pip install -e ".[dev]"` 成功（需 `--index-url https://pypi.org/simple`，
  本机默认的清华源返回 403）。
- `panvariome version` 与 `python -m panvariome.cli version` 均退出码 0，输出正常。
- `pytest -q` → **4 passed**（`tests/test_cli/test_version.py`：退出码、版本串、
  Python/SQLite 字段、`--help` 列出 version、未知命令非零退出）。
- 依赖实际版本：pandas 3.0.2 / numpy 2.4.4 / matplotlib 3.10.8 / typer 0.29.1 / rich 15.0.0。

### 未决

- 见 `MIGRATION_AUDIT.md` §9；Q1–Q3 需在 Phase 3 前确认。
