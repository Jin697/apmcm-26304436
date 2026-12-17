# LaTeX 模板说明（2026 APMCM 英文主赛项）

## 官方硬性格式（先看）

- 英文；字号 **11 或 12**（模板用 12pt Times 系列）；页面 A4。
- **摘要页必须是第一页，目录页必须是第二页**；正文从目录页之后开始。
- **正文（含摘要页+目录页）≤25 页；附录页数不限**。
- 正文、图表中**不得出现中文**（官方 AI 规则要求的中文声明放在参考文献之后，属例外）。
- 论文还应包括：问题重述、模型假设、符号说明、模型评价、模型分析、参考文献、附录。
- **每一页顶部**：`Team # <参赛编号>  Page x of N`，例如 `Team # apmcm26304436 Page 10 of 20`。
  模板使用 `fancyhdr + lastpage`，摘要页、目录页、正文、附录都有页眉；页眉不含身份信息。
- 任何页面不得出现姓名、学校、指导教师等身份信息；只能出现参赛编号。
- 自己编写的程序**必须放入论文附录**；附录还要写软件名称与关键命令；
  源程序同时放入支撑材料。
- 参考文献按官方 `[M]/[J]/网址` 格式、按引用顺序、书籍含页码。
- 表题在上、图题在下是本框架推荐（官方未强制）。
- 提交文件名：`题号+编号.pdf`，如 `Aapmcm26304436.pdf`。
- AI 使用：必须按 `knowledge/ai-usage-rules.md` 标注、列参考文献、写声明、
  提交 `AI工具使用详情.pdf`；未使用则写“本参赛队未使用任何AI工具”。
- 官方规范全文：`knowledge/2026-apmcm-rules.md`；官方模板/承诺书见 `templates/official/`。
- 若官方模板与本地模板版式不同，**优先使用官方模板**，保留本框架的内容与检查流程。

## 快速开始

```bash
cp -R templates/latex workspace/2026-A/paper
cd workspace/2026-A/paper
# 修改 preamble.tex 的 \teamnumber（不含题号）、\problemchosen、\papertitle
./build.sh
```

模板已在本机（TeX Live / latexmk + XeLaTeX）验证可编译；推荐用 XeLaTeX（可处理中文路径与官方中文声明）。

## 结构

- `main.tex`：文档类与宏包；`12pt`、A4；XeLaTeX 用 `fontspec/unicode-math` + Times 克隆字体，pdfLaTeX 用 `newtx`；按顺序 `\input` 各节。
  目录页固定为第二页（官方要求）。
- `preamble.tex`：**参赛编号、题号、年份、标题**；`\teamid` 自动生成“题号+编号”；
  页眉 `Team \# \teamnumber` + `Page \thepage\ of \pageref{LastPage}`；
  AI 标注宏 `\aiassist{...}{n}`；目录/图表/代码样式。
- `sections/00_summary.tex`：**第一页摘要页**；含检查标记
  `% ==================== ABSTRACT START/END ====================`，不要删除。
- `sections/10_references.tex`：参考文献 + **AI 使用声明**（二选一）；
  末尾 `\label{main:last}` 仅为兼容旧模板。
- `sections/11_appendix.tex`：**必须保留**；含软件/命令、源程序、AI 详情说明。
- `sections/01_introduction.tex` … `09_conclusion.tex`：按 `paper-anatomy.md` 推荐结构分节。
- `build.sh`：两遍 `latexmk`，清理中间文件，保留 `main.pdf`。

## 必改项（提交前）

- [ ] `\teamnumber`（如 `apmcm26304436`，**不含题号**）、`\problemchosen`（A/B/C/D）、
      `\contestyear`、`\papertitle`
- [ ] 所有 `\todo{...}`，并删除 `preamble.tex` 里的 `\todo` 宏定义（自动检查会报 hard fail）
- [ ] 示例表格/公式/算法换成真实内容
- [ ] 文献 `10_references.tex` 换成真实可核验来源；按实际引用保留
- [ ] **AI 声明**：使用 AI 则保留工具条目、正文 `\aiassist`、使用说明；
      未使用则写“本参赛队未使用任何AI工具”。删除 `\todo`
- [ ] 附录代码与 `../code/` 一致；说明软件/关键命令；不要省略附录
- [ ] 图片放入 `paper/figures/`；图中不得有中文
- [ ] 摘要 300–500 词，且与题目、关键词同在第一页
- [ ] 非原创图/表/引语已在引用位置注明来源

## 常用命令

```bash
# 在项目根目录运行（推荐）
python3 tools/check_paper.py workspace/2026-A/paper/main.tex --compile

# 在 paper/ 目录编译
latexmk -xelatex -interaction=nonstopmode main.tex
latexmk -c
```

## 注意

- 官方规则 PDF 的承诺书后缀为 `cns`；个别转发写 `ens`，提交前核对报名系统。
- 正文（含摘要页+目录页）必须 ≤25 页；附录不限，但**不要删附录中的源程序**。
- 目录页必须是第二页，且目录不能跨页；摘要页必须能在一页内放下。
  若目录超一页，可在 `preamble.tex` 把 `\setcounter{tocdepth}{1}` 改为 `{0}`（只列章节）。
- 图表用 `booktabs` 三线表；公式用 `equation/align`；**图注在下、表注在上**（推荐）。
- 使用 AI 的参赛队：`\aiassist` 的编号必须与参考文献中的 AI 工具条目对应；
  `tools/check_paper.py` 会检查声明、工具条目与 `AI工具使用详情.pdf`。
