# SILVA 144 与 GTDB R232 的 SSU 分类参考库

[English](README.md) · [发布页面](https://github.com/ypchan/sintax_silva144_gtdbr232/releases) · [原始数据链接](README.md#1-fetch-and-check-original-inputs) · [排除清单](data/excluded_ssu.tsv)

这套数据包含两个 VSEARCH SINTAX 库和一个 SINA ARB 库。GTDB 两个库共享 201,010 条 SSU 的序列编号与分类信息，可用于比较两种分类方法。SILVA 库另含真核生物，适用于需要更广分类范围的分析。

> **发布状态**　服务器打包与校验已完成。数据包尚待上传到 GitHub Releases，发布后可使用下方下载命令。原始数据下载和重建不依赖成品包。

| 压缩包 | 解压后的文件 | 记录数 |
|---|---|---:|
| `GTDB_R232_SINTAX.tar.gz` | `gtdb232_longest.sintax.fa` | 201,010 |
| `GTDB_R232_ARB.tar.gz` | `gtdbr232_10kcontig_arc900_bac1200.arb` | 201,010 |
| `SILVA_144_SINTAX.tar.gz` | `SILVA_144_SSURef_NR99.sintax.fa` | 905,628 |

## 下载与校验

在 Linux 或 WSL 中运行。需要 Git、Bash、curl、tar 和 sha256sum。

```bash
git clone https://github.com/ypchan/sintax_silva144_gtdbr232.git
cd sintax_silva144_gtdbr232
bash scripts/download_release.sh all
(cd downloads && sha256sum -c SHA256SUMS)
mkdir -p db results
for f in downloads/*.tar.gz; do tar -xzkf "$f" -C db; done
```

只下载一个库时，将 `all` 换成 `gtdb`、`arb` 或 `silva`。脚本会单独校验该文件。只下载一个包时跳过全量校验命令，解压相应的包即可。请使用新的解压目录，防止混用不同版本。

## 分类示例

输入文件 `queries.fa` 使用唯一的序列 ID。SINTAX 只需要 VSEARCH，ARB 需要 SINA。完整重建环境可参考以下命令。

```bash
conda create -n ssu-ref --override-channels -c conda-forge -c bioconda python=3.10 vsearch=2.30.0 sina=1.7.2 aria2
conda activate ssu-ref
mkdir -p results
```

### VSEARCH SINTAX

```bash
vsearch --sintax queries.fa --db db/gtdb232_longest.sintax.fa \
  --strand both --sintax_cutoff 0.80 --randseed 42 --threads 1 \
  --tabbedout results/gtdb232.sintax.tsv

vsearch --sintax queries.fa --db db/SILVA_144_SSURef_NR99.sintax.fa \
  --strand both --sintax_cutoff 0.80 --randseed 42 --threads 1 \
  --tabbedout results/silva144.sintax.tsv
```

示例检查正反两条链，设定随机种子并用单线程降低重复运行间的差异。0.80 是示例支持度阈值，请用目标扩增区域和读长对应的对照数据校准。输出四列依次为查询 ID、带支持度的分类、方向和通过阈值的分类。

### SINA 比对与共同祖先分类

```bash
ARB=db/gtdbr232_10kcontig_arc900_bac1200.arb
test -s "$ARB" && sina --db "$ARB" -i queries.fa \
  -o results/queries.aligned.fa -o results/gtdb232.sina.csv \
  --search --lca-fields tax_gtdb --fields nearest_slv,lca_tax_gtdb \
  --fasta-write-dna --threads 2
```

`nearest_slv` 是 SINA 的最近邻输出字段，当前所用的分类体系为 GTDB。`lca_tax_gtdb` 为共同祖先分类。其余检索参数沿用 [SINA 1.7.2 默认值](https://sina.readthedocs.io/en/stable/commandline.html)。运行前请确认数据库文件存在，目录可写，避免 SINA 在错误路径创建空库。

**本次发布使用九字段 V1**。抽样读取可用下面的命令。

```bash
test -s "$ARB" && sina --prealigned -i "$ARB" --select-step 20000 \
  -o results/reference_fields.csv \
  --fields full_name,acc,tax_gtdb,gtdb_genome,gtdb_locus,gtdb_location,contig_bp,ssu_bp
head -n 5 results/reference_fields.csv
```

| 字段 | 用途 |
|---|---|
| `name` | 自动输出的 SSU 编号，与 GTDB SINTAX 库一致 |
| `acc` | ARB 自动生成的 accession |
| `tax_gtdb`、`full_name` | 相同的 GTDB 七级谱系，推荐用 `tax_gtdb` 分类 |
| `gtdb_genome`、`gtdb_locus` | 来源基因组与位点标识 |
| `gtdb_location` | 原始标题中的位置字符串，仅凭该值无法推断基因组坐标 |
| `contig_bp`、`ssu_bp` | 来源 contig 长度和 SSU 实际长度，单位 bp |

V1 在比对或检索时可能出现 `loadKey failed`。SINA 会额外读取 `version`、`start` 和 `stop`，这三个字段未包含在 V1 中，最近邻标识可能不完整。若需要这些字段，可另建 V2。V2 为本地 ARB 编号定义版本 1，用 `1..ssu_bp` 表示去除比对空位后的 SSU 全长，同时保留独立的 `gtdb_location`。

## 从原始数据重建

在仓库根目录使用 Linux、Python 3.10+ 和 aria2c。重建 ARB 还需要 SINA 1.7.2。下载程序按固定版本获取文件并验证 SHA-256。[六个原始文件的链接及用途](README.md#1-fetch-and-check-original-inputs)和[校验逻辑](scripts/download_sources.py)均在仓库中。

```bash
python3 scripts/download_sources.py all
python3 scripts/download_sources.py all --verify-only
```

如果只需要 GTDB SINTAX，下载组为 `gtdb`。构建 ARB 使用 `gtdb template`。SILVA SINTAX 独立使用 `silva`。

### GTDB R232

```bash
python3 scripts/prepare_gtdb.py --raw raw
python3 scripts/audit_exclusions.py --inputs inputs
python3 scripts/build_longest.py --out no_ties_201010 --references --prepare-only -t 2
```

1. 读取 `ssu_all_r232.fna.gz` 的 1,133,006 条 SSU，使用 `~` 前的基因组编号匹配古菌和细菌分类表。`R` 编号对应原始 FASTA 中从 1 开始的记录序号。
2. 筛选 contig 长度严格大于 10,000 bp、古菌 SSU 至少 900 bp、细菌 SSU 至少 1,200 bp 的拷贝。SSU 长度按实际序列计算，保留 674,155 条。
3. 序列转为大写并将 U 转为 T。保留 IUPAC 模糊碱基和原始方向，按完整序列完全相同分组，得到 201,031 组。`U` 编号按首次出现的顺序分配。
4. 在每组最长的合格 contig 中检查谱系。如果并列的最长 contig 对应多条不同谱系，整组排除，共 21 组、95 条合格拷贝。其余 674,060 条拷贝来自 217,636 个基因组。
5. 每组取最长 contig 的完整分类。同一谱系内并列时保留最早的原始行，排除后保留原编号。最终得到古菌 5,577 条、细菌 195,433 条。

同一基因组内不同序列的拷贝可以同时保留。跨基因组的相同序列只保留一个代表。仍有 3,600 个保留组在来源记录中具有多条谱系，按最长 contig 规则选定标签，物种水平的分辨能力需要另行评估。

`no_ties_201010/longest_contig/` 中的 `representatives.tsv`、`copy_to_record.tsv` 和 `conflict_winners.tsv` 分别提供代表信息、原始拷贝映射和冲突记录。`references/` 中生成 SINTAX FASTA、普通分类 FASTA、标题映射和校验文件。`build_sintax.py --db gtdb232` 是另一种全拷贝导出，与本次发布的代表集不同。

### GTDB ARB

```bash
python3 scripts/build_longest.py --references --schema v1 --probe-only \
  --arb raw/SILVA_144_SSURef_NR99_opt.arb.gz -t 2
python3 scripts/build_longest.py --references --schema v1 \
  --arb raw/SILVA_144_SSURef_NR99_opt.arb.gz -t 2
```

SILVA 144 NR99 ARB 提供 50,000 列比对坐标，分类来自 GTDB。首批比对 64 条，抽取 9 条检查 ARB 字段，后续每批最多 25,000 条。中断后重复同一命令可复用通过检查的批次。程序逐条回读序列和字段，并测试两个域的分类检索。`-t` 表示 SINA 线程上限，ARB 写入阶段为串行。

发布版是在已有比对的基础上补写 V1 字段的，保留了已有的 ARB accession。上面的命令在首次建库时直接写入 V1 字段。独立重建时请按序列 ID 对比结果，二进制文件的哈希值可能不同。

如需 V2，可通过新的输出目录和 `--schema v2` 重建。若已有完整的 V1 工作目录，可运行 `python3 scripts/upgrade_r232_fields.py --probe-only` 测试，再用 `python3 scripts/upgrade_r232_fields.py -t 2` 单独生成 V2。此升级需要构建记录、代表表和 ARB，只有下载的成品 ARB 时请从原始数据重建。

### SILVA 144 SINTAX

```bash
python3 scripts/build_sintax.py --db silva144 --flat -t 2 \
  --silva raw/SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz \
  --ranks raw/tax_slv_ssu_144.txt.gz --out results/silva144
```

保留 NR99 截短 FASTA 的全部 905,628 条序列，包括古菌 32,178 条、细菌 626,354 条、真核生物 247,096 条。保留细胞器、未定分类与重复序列。古菌和细菌按域到属的前七级转换，真核生物通过完整祖先路径匹配分类等级表。同一等级重复出现时采用最深的匹配。末尾的自由文本物种说明不用于推断种级分类。

分类名中的空白替换为下划线，保留 GTDB 分类后缀，对保留字符进行百分号编码。重复的序列编号追加 `_rowN`。输出包含 SINTAX FASTA、原始标题映射和汇总 JSON。

## 校验、打包与引用

```bash
PYTHONPATH=scripts python3 -m unittest discover -s tests -v
python3 scripts/release.py pack \
  --arb no_ties_201010/gtdbr232_10kcontig_arc900_bac1200.arb \
  --report no_ties_201010/verified.json \
  --silva results/silva144/SILVA_144_SSURef_NR99.sintax.fa --out release
python3 scripts/release.py verify release
```

离线测试中的 SINA 调用使用模拟数据。独立压缩包校验会检查归档文件名、SHA-256、FASTA 格式与域计数，对 ARB 仅检查二进制文件标识。完整 ARB 字段与序列校验由服务器构建流程完成。

GTDB 衍生数据遵循 [GTDB 许可](https://gtdb.ecogenomic.org/licenses)和 [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)。SILVA 衍生数据遵循 [SILVA 144 许可](https://www.arb-silva.de/fileadmin/silva_databases/release_144/Exports/LICENSE.txt)和 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。请引用所用数据库、版本和[分析工具](README.md#attribution-and-reuse)。
