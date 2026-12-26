# LaTeX 版笔记使用说明（数学公式排版版）

## 1. 目录结构

- `D:/复习/LaTeX版/<科目>/<文件名>.pdf`：可直接阅读的 PDF（30 份笔记，已生成，合计 276 页）。
- `D:/复习/LaTeX版/<科目>/<文件名>.tex`：对应的 LaTeX 源码（XeLaTeX + ctexart + unicode-math）。
- `D:/复习/00_全部笔记目录.pdf`：全部笔记的目录入口（30 份，按科目列份数、页数小计与每份页数，可点击条目打开对应 PDF）；源码为同目录 `D:/复习/00_全部笔记目录.tex`，新增笔记后需手动补条目并用 XeLaTeX 重编，`build_latex.py` 不会自动更新它。
- `D:/复习/LaTeX版/build_latex.py`：把 `D:/复习` 下所有 Markdown 笔记重新转换并编译。
- `D:/复习/LaTeX版/build_all.bat`：双击即可重建全部 PDF。

## 2. 阅读方式

**直接看 PDF（推荐）：**

- 在 VS Code 文件树打开 `LaTeX版\科目\xxx.pdf`，用内置 PDF 预览；
- 或双击 PDF 用 Edge / Chrome 打开。

**改 `.tex` 源码：VS Code + LaTeX Workshop：**

- 本工作区已配置 `.vscode/settings.json`：编译工具为 `xelatex`，保存 `.tex` 自动编译，右侧 PDF 标签页预览；
- 已安装扩展 `james-yu.latex-workshop`；
- 快捷键：`Ctrl+Alt+B` 编译，`Ctrl+Alt+V` 打开 PDF 预览。

## 3. 重新生成全部笔记

在 CMD 中：

```cmd
cd /d D:/复习/LaTeX版
python build_latex.py
```

或双击 `build_all.bat`。只生成 `.tex` 不编译：

```cmd
python build_latex.py --tex-only
```

只处理某一个文件：

```cmd
python build_latex.py 信息论\信息论作业详解_第8-9次.md
```

> 重新编译会在各科目目录留下 `.aux`、`.log`、`.toc` 等中间文件，可忽略；如需清理，把它们移到别处或删除即可，不影响 PDF。

## 4. 排版说明（数学公式）

- 正文与显示公式使用 **XeLaTeX + `unicode-math` + `Cambria Math`**，公式是真正的数学环境排版（积分、求和、上下标、根号、希腊字母等）。
- 自动转换规则：
  - 反引号内的公式（如 `` `h(X)=−∫f ln f` ``）自动变为行内数学 `\(...\)`；
  - 公式代码块自动变为显示数学 `\[...\]` / `gathered`；
  - 支持常见写法：`x_i`、`x^{...}`、`x^(...)`、`√(...)`、`√n`、`Σ`、`∫`、`μ`、`θ̂`、`x̄`、`Xᵀ`、`X⁻¹`、`x²`、`x₁`、`K_V`、`p_good` 等；
  - 中文注释自动包进 `\text{...}`；
  - 正文中没有加反引号的简单符号（如 `K_V`、`S^n`、`E^2_+`）也会自动包成行内数学。
- 算法伪代码块（如追赶法、CG、Jacobi、二分法、反幂法、`for` / `if` / `输入` / `返回` 等）也按“行内数学 + 文本”排版：`β_2`、`c'_{i−1}` 等下标统一显示为数学下标，不再出现下划线；关键词 `for/if/else/break` 用正体，缩进关系保留。
- 树状图/章节地图块同样改为文字与数学混排，下标统一为数学下标（树线字符保留）。
- 真正保留为等宽代码块的只有标了 `matlab` 等语言的程序代码（例如程序作业 7 的 MATLAB 脚本）。
- 含原始 ASCII 对齐的矩阵（如三对角矩阵 `T = [ α₁ β₂ ... ]`）会尽量保留列间空隙；多行矩阵用 `gathered` 分行。
- 极少数无法安全自动转化的正文片段保留普通文本；如需把某一段改得更漂亮，直接改对应 `.tex` 即可。

## 5. 文件对应关系

`LaTeX版/<科目>/<同名>.tex` 与 `D:/复习/<科目>/<同名>.md` 一一对应。修改 Markdown 后重新运行 `build_latex.py` 即可更新 PDF。
