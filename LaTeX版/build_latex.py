# -*- coding: utf-8 -*-
"""将 D:/复习 下的 Markdown 笔记转换为 LaTeX 并编译 PDF（公式自动转数学环境）。
用法：
    python build_latex.py                 # 转换并编译全部
    python build_latex.py --tex-only      # 只生成 .tex
    python build_latex.py 信息论/xxx.md   # 只处理指定文件
"""
import os, re, sys, subprocess
from pathlib import Path

OUT_ROOT = Path(__file__).resolve().parent
ROOT = OUT_ROOT.parent
EXCLUDE_DIRS = {".workbuddy", "LaTeX版", ".vscode", "程序作业7_参考代码", "GitHub公式版"}

ESC = {
    "\\": r"\textbackslash{}",
    "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "/": r"/\allowbreak{}",
    "_": r"\_\allowbreak{}", "{": r"\{", "}": r"\}",
    "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
    "<": r"\textless{}", ">": r"\textgreater{}",
}

def escape_text(s: str) -> str:
    return "".join(ESC.get(ch, ch) for ch in s)

# ---------- 纯文本公式 -> LaTeX 数学 ----------

def escape_braces_keep_groups(s):
    out = []
    keep_stack = []
    last_nonspace = ""
    for ch in s:
        if ch == "{":
            if last_nonspace in ("^", "_"):
                keep_stack.append(True); out.append("{")
            else:
                keep_stack.append(False); out.append(r"\{")
        elif ch == "}":
            if keep_stack:
                kept = keep_stack.pop()
                out.append("}" if kept else r"\}")
            else:
                out.append(r"\}")
        else:
            out.append(ch)
        if not ch.isspace():
            last_nonspace = ch
    return "".join(out)

def replace_paren_after_marker(s, marker):
    out = []
    i = 0; n = len(s)
    while i < n:
        if s[i] == marker and i + 1 < n and s[i + 1] == "(":
            j = i + 2; depth = 1
            while j < n and depth > 0:
                if s[j] == "(": depth += 1
                elif s[j] == ")": depth -= 1
                j += 1
            if depth == 0:
                out.append(marker + "{" + s[i+2:j-1] + "}")
                i = j
                continue
        out.append(s[i]); i += 1
    return "".join(out)

def convert_sqrt(s):
    out = []
    i = 0; n = len(s)
    while i < n:
        if s[i] != "√":
            out.append(s[i]); i += 1; continue
        i += 1
        if i >= n:
            out.append(r"\sqrt"); continue
        if s[i] in "([":
            open_ch = s[i]; close_ch = ")" if open_ch == "(" else "]"
            depth = 0; j = i
            while j < n:
                if s[j] == open_ch: depth += 1
                elif s[j] == close_ch:
                    depth -= 1
                    if depth == 0:
                        j += 1; break
                j += 1
            if depth == 0:
                out.append(r"\sqrt{" + s[i+1:j-1] + "}")
                i = j; continue
        m = re.match(r"\d+(?:\.\d+)?|[A-Za-z]|[\u0370-\u03ff]", s[i:])
        if m:
            tok = m.group(0); i += len(tok)
            m2 = re.match(r"_[A-Za-z0-9]+", s[i:])
            if m2:
                tok += m2.group(0); i += len(m2.group(0))
            if s[i:i+1] == "²":
                tok += "^2"; i += 1
            if tok in ("Σ", "∑", "∏"):
                m3 = re.match(r"\([^()]*(?:\([^()]*\)[^()]*)*\)", s[i:])
                if m3:
                    tok += m3.group(0); i += len(m3.group(0))
                    if s[i:i+2] == "^2":
                        tok += "^2"; i += 2
            out.append(r"\sqrt{" + tok + "}")
        else:
            out.append(r"\sqrt")
    return "".join(out)

SUP_MAP = {"⁰":"0","¹":"1","²":"2","³":"3","⁴":"4","⁵":"5","⁶":"6","⁷":"7","⁸":"8","⁹":"9","⁺":"+","⁻":"-","ⁿ":"n"}
SUB_MAP = {"₀":"0","₁":"1","₂":"2","₃":"3","₄":"4","₅":"5","₆":"6","₇":"7","₈":"8","₉":"9","₊":"+","₋":"-"}

def replace_unicode_scripts(s):
    s = s.replace("⁻¹", "^{-1}").replace("⁻²", "^{-2}").replace("⁻³", "^{-3}")
    s = s.replace("ᵀ", "^{T}")
    def repl_sup(m):
        return "^{" + "".join(SUP_MAP[c] for c in m.group(0)) + "}"
    s = re.sub(r"[⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻ⁿ]+", repl_sup, s)
    def repl_sub(m):
        return "_{" + "".join(SUB_MAP[c] for c in m.group(0)) + "}"
    s = re.sub(r"[₀₁₂₃₄₅₆₇₈₉₊₋]+", repl_sub, s)
    return s

def wrap_cjk(s):
    return re.sub(r"[\u4e00-\u9fff\u3000-\u303f\uff00-\uffef├│└┌┐─▼★✓✗①②③]+",
                  lambda m: r"\text{" + m.group(0) + "}", s)

OPS = {
    "max": r"\max", "min": r"\min", "lim": r"\lim", "sup": r"\sup", "inf": r"\inf",
    "ln": r"\ln", "log": r"\log", "exp": r"\exp", "sin": r"\sin", "cos": r"\cos",
    "tan": r"\tan", "det": r"\det", "dim": r"\dim", "ker": r"\ker", "Pr": r"\Pr",
    "sgn": r"\operatorname{sgn}", "tr": r"\operatorname{tr}", "Var": r"\operatorname{Var}",
    "Cov": r"\operatorname{Cov}", "supp": r"\operatorname{supp}",
    "diag": r"\operatorname{diag}", "rank": r"\operatorname{rank}", "mod": r"\bmod",
    "for": r"\text{for}", "if": r"\text{if}", "else": r"\text{else}", "while": r"\text{while}",
    "break": r"\text{break}", "return": r"\text{return}",
}

PRE_ACC = {
    "Ā": r"{\bar{A}}", "ā": r"{\bar{a}}", "ē": r"{\bar{e}}", "Ĝ": r"{\hat{G}}",
    "Ū": r"{\bar{U}}", "Ŵ": r"{\hat{W}}", "ŵ": r"{\hat{w}}", "Ŷ": r"{\hat{Y}}",
    "ŷ": r"{\hat{y}}", "Ȳ": r"{\bar{Y}}", "ȳ": r"{\bar{y}}", "Â": r"{\hat{A}}",
    "à": r"{\text{à}}", "ã": r"{\text{ã}}", "è": r"{\text{è}}", "é": r"{\text{é}}",
    "ö": r"{\text{ö}}",
}

def plain_to_math(s):
    s = s.strip()
    # 原文中的反斜杠只用于集合差，如 E^2\{0}；先转为 \setminus
    s = s.replace("\\", r" \setminus ")
    s = escape_braces_keep_groups(s)
    for k, v in PRE_ACC.items():
        s = s.replace(k, v)
    s = re.sub(r"([A-Za-z\u0370-\u03ff])[\u0302]", r"{\\hat{\1}}", s)
    s = re.sub(r"([A-Za-z\u0370-\u03ff])[\u0304]", r"{\\bar{\1}}", s)
    s = re.sub(r"([A-Za-z\u0370-\u03ff])[\u0303]", r"{\\tilde{\1}}", s)
    s = s.replace("\u0302", "").replace("\u0304", "").replace("\u0303", "")
    s = replace_paren_after_marker(s, "^")
    s = replace_paren_after_marker(s, "_")
    # 单字母 + 数字：X1 -> X_{1}（不处理 log2、已经带下标的情况）
    s = re.sub(r"(?<![A-Za-z0-9_^\\])([A-Za-z\u0370-\u03ff])([0-9]+)(?![A-Za-z0-9])", r"\1_{\2}", s)
    # 下标/上标整体加括号：_n1 -> _{n1}，_good -> _{\mathrm{good}}
    s = re.sub(r"\^([A-Za-z]{2,})(?![A-Za-z0-9_])", lambda m: r"^{\mathrm{" + m.group(1) + r"}}", s)
    def repl_sub_alpha(m):
        tok = m.group(1)
        if tok.isalpha():
            return r"_{\mathrm{" + tok + "}}"
        return "_{" + tok + "}"
    s = re.sub(r"_([A-Za-z0-9]{2,})(?![A-Za-z0-9_])", repl_sub_alpha, s)
    s = re.sub(r"\^([0-9]{2,})(?![0-9])", r"^{\1}", s)
    s = re.sub(r"\^(-[0-9]+)", r"^{\1}", s)
    s = convert_sqrt(s)
    s = replace_unicode_scripts(s)
    s = s.replace("½", r"\tfrac{1}{2}").replace("¼", r"\tfrac{1}{4}").replace("¾", r"\tfrac{3}{4}")
    s = s.replace("−", "-")
    s = s.replace("%", r"\%").replace("#", r"\#").replace("&", r"\&")
    s = s.replace("~", r"\sim ")
    for k, v in OPS.items():
        s = re.sub(r"(?<![A-Za-z])" + k + r"(?![A-Za-z])", lambda m, v=v: v, s)
    s = re.sub(r" {2,}", lambda m: r" \quad ", s)
    s = wrap_cjk(s)
    s = re.sub(r"(?<![A-Za-z])(nat|bit)(?![A-Za-z])", lambda m: r"\,\text{" + m.group(1) + "}", s)
    return s

MATH_IND = set("=<>≤≥≠≈≃≅≍≪≫≺≻≼≽⊂⊆⊃∈∉→←↔⇒⇔↦∑∏∫√∞±∓×·÷∂∇∀∃∅∩∪⊕⊗⊥⟂‖⟨⟩^_|−½¼¾")

def looks_like_math(s: str) -> bool:
    if not s.strip():
        return False
    if re.search(r"\.(pdf|md|m|pptx|jpg|jpeg|png|txt|tex|zip)\b", s, re.I):
        return False
    if "http" in s or s.startswith("D:") or s.startswith("C:"):
        return False
    if re.search(r"(chapter|lecture|exe)\d*[_*]", s, re.I):
        return False
    if any("\u4e00" <= ch <= "\u9fff" for ch in s):
        return False
    if len(s) > 160:
        return False
    if any(ch in MATH_IND for ch in s):
        return True
    if any("\u0370" <= ch <= "\u03ff" for ch in s):
        return True
    if any(ch in "⁰¹²³⁴⁵⁶⁷⁸⁹ⁿ₀₁₂₃₄₅₆₇₈₉₊₋" for ch in s):
        return True
    if any(ch in s for ch in "\u0302\u0304\u0303"):
        return True
    return False

SIMPLE_MATH_RE = re.compile(r"(?<![A-Za-z0-9_\\])([A-Za-z\u0370-\u03ffℓ])((?:[_^](?:[A-Za-z0-9*+\u0370-\u03ff]+|\{[^{}]*\}))+)(?![A-Za-z0-9_])")

def inline(text: str) -> str:
    codes = []
    def repl_code(m):
        codes.append(m.group(1))
        return "\x00%d\x00" % (len(codes) - 1)
    text = re.sub(r"`([^`]*)`", repl_code, text)
    # 正文中没有加反引号的简单符号，如 K_V、S^n、E^2_+，自动包成行内数学
    extra = []
    def repl_math(m):
        extra.append(m.group(0))
        return "\x01%d\x01" % (len(extra) - 1)
    text = SIMPLE_MATH_RE.sub(repl_math, text)
    text = escape_text(text)
    text = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", text)
    def restore(m):
        raw = codes[int(m.group(1))]
        if looks_like_math(raw):
            return r"\(" + plain_to_math(raw) + r"\)"
        return r"\texttt{" + escape_text(raw) + "}"
    text = re.sub(r"\x00(\d+)\x00", restore, text)
    def restore_math(m):
        return r"\(" + plain_to_math(extra[int(m.group(1))]) + r"\)"
    text = re.sub(r"\x01(\d+)\x01", restore_math, text)
    return text

# ---------- 表格 ----------

def split_row(line: str):
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|") and not s.endswith("\\|"):
        s = s[:-1]
    cells, cur, i = [], [], 0
    in_code = False
    while i < len(s):
        if s[i] == "`":
            in_code = not in_code
            cur.append(s[i]); i += 1
        elif (not in_code) and s[i] == "\\" and i + 1 < len(s) and s[i + 1] == "|":
            cur.append("|"); i += 2
        elif (not in_code) and s[i] == "|":
            cells.append("".join(cur).strip()); cur = []; i += 1
        else:
            cur.append(s[i]); i += 1
    cells.append("".join(cur).strip())
    return cells

def is_sep(line: str) -> bool:
    s = line.strip()
    if not (s.startswith("|") and s.endswith("|")):
        return False
    cells = split_row(s)
    if not cells:
        return False
    for c in cells:
        c = c.strip()
        if not c or not re.fullmatch(r":?-+:?", c):
            return False
    return True

def table_latex(rows):
    ncol = max(len(r) for r in rows)
    norm = []
    for r in rows:
        r = list(r)
        if len(r) < ncol:
            r += [""] * (ncol - len(r))
        elif len(r) > ncol:
            r = r[:ncol-1] + [" | ".join(r[ncol-1:])]
        norm.append(r)
    if ncol >= 7:
        font = r"\tiny"
    elif ncol >= 5:
        font = r"\scriptsize"
    elif ncol >= 3:
        font = r"\scriptsize"
    else:
        font = r"\small"
    spec = " ".join([r">{\raggedright\arraybackslash}p{\dimexpr(\linewidth-\tabcolsep*%d)/%d\relax}" % (2*ncol, ncol)] * ncol)
    out = [
        font, r"\setlength{\tabcolsep}{3pt}", r"\renewcommand{\arraystretch}{1.18}",
        r"\begin{longtable}{" + spec + "}", r"\hline",
        " & ".join(inline(c) for c in norm[0]) + r" \\", r"\hline", r"\endhead",
    ]
    for r in norm[1:]:
        out.append(" & ".join(inline(c) for c in r) + r" \\")
    out += [r"\hline", r"\end{longtable}"]
    return out

# ---------- 代码块：数学 or 原文 ----------

ART_CHARS = set("├│└┌┐─▼★✓✗①②③")
ALGO_PAT = re.compile(r"^\s*(for |if |while |输入|输出|返回|给定|解：|实验\d)")

def is_math_block(lang, lines):
    if lang.strip():
        return False
    if not any(l.strip() for l in lines):
        return False
    txt = "\n".join(lines)
    if any(ch in txt for ch in ART_CHARS):
        return False
    if any(ALGO_PAT.match(l) for l in lines):
        return False
    if any(re.match(r"^\s*[-•]\s+", l) for l in lines):
        return False
    cjk = sum(1 for ch in txt if "\u4e00" <= ch <= "\u9fff")
    rel = sum(txt.count(c) for c in "=≤≥≠≈≃≅∈⊂⊆→⇒∑∫√∏±×")
    if cjk > 0.32 * max(1, len(txt)) and rel < 3:
        return False
    return True

def render_math_block(lines):
    chunks, cur = [], []
    for ln in lines:
        if not ln.strip():
            if cur:
                chunks.append(cur); cur = []
        else:
            cur.append(ln.rstrip())
    if cur:
        chunks.append(cur)
    out = []
    for chunk in chunks:
        for s in range(0, len(chunk), 8):
            part = chunk[s:s+8]
            rows = [plain_to_math(r) for r in part]
            rows = [r for r in rows if r.strip()]
            if not rows:
                continue
            if len(rows) == 1:
                out.append("\\[\n" + rows[0] + "\n\\]")
            else:
                out.append("\\[\n\\begin{gathered}\n" + " \\\\\n".join(rows) + "\n\\end{gathered}\n\\]")
    return out

def render_pseudo_block(lines):
    out = [r"\begin{mdpseudo}"]
    for ln in lines:
        if not ln.strip():
            out.append(r"\par")
            continue
        ln2 = ln.replace("\t", "    ")
        indent = len(ln2) - len(ln2.lstrip(" "))
        content = ln2.strip()
        latex = plain_to_math(content)
        # 伪代码/树图行里的空格在数学模式中会被忽略；显式转成控制空格以保留词间间隔
        latex = re.sub(r" {2,}", lambda m: r"\quad ", latex)
        latex = latex.replace(" ", r"\ ")
        out.append(r"\noindent\hspace*{%.2fem}\(%s\)\par" % (0.55 * indent, latex))
    out.append(r"\end{mdpseudo}")
    return out

# ---------- 主转换 ----------

PRE = r"""\documentclass[11pt,a4paper]{ctexart}
\usepackage[margin=1.75cm]{geometry}
\usepackage{amsmath}
\usepackage{fontspec}
\usepackage{unicode-math}
\setmainfont{DejaVu Sans}
\setmonofont{DejaVu Sans Mono}[Scale=0.90]
\setmathfont{Cambria Math}
\usepackage{newunicodechar}
\newunicodechar{⟂}{\ensuremath{\perp}}
\newunicodechar{⋮}{\ensuremath{\vdots}}
\newunicodechar{⋱}{\ensuremath{\ddots}}
\newunicodechar{ℓ}{\ensuremath{\ell}}
\newunicodechar{∎}{\text{□}}
\newunicodechar{≪}{\ensuremath{\ll}}
\newunicodechar{≫}{\ensuremath{\gg}}
\newunicodechar{⑪}{(11)}
\newunicodechar{⑫}{(12)}
\newunicodechar{⑭}{(14)}
\newunicodechar{⑯}{(16)}
\usepackage{fvextra}
\usepackage{longtable,array,booktabs}
\usepackage{xcolor}
\usepackage{textcomp}
\usepackage[hidelinks,bookmarks=true]{hyperref}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0.32em}
\setcounter{secnumdepth}{0}
\setcounter{tocdepth}{2}
\linespread{1.10}
\setlength{\emergencystretch}{3em}
\sloppy
\allowdisplaybreaks
\DefineVerbatimEnvironment{mdcode}{Verbatim}{breaklines=true,breakanywhere=true,fontsize=\small,frame=leftline,framesep=4pt,rulecolor=\color{gray!45},xleftmargin=0.4em}
\newenvironment{mdquote}{\begin{quote}\small\color{black!75}}{\end{quote}}
\newenvironment{mdpseudo}{\begin{quote}\small\setlength{\parindent}{0pt}\setlength{\parskip}{0.18em}\color{black!82}}{\end{quote}}
"""

def convert(md: Path):
    lines = md.read_text(encoding="utf-8").splitlines()
    title = None
    body = []
    i = 0
    in_code = False
    code_lang = ""
    code_lines = []
    para = []

    def flush_para():
        nonlocal para
        if para:
            body.append(inline(" ".join(para)))
            para = []

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if line.startswith("```"):
            flush_para()
            if not in_code:
                in_code = True; code_lang = line[3:].strip(); code_lines = []
            else:
                in_code = False
                if is_math_block(code_lang, code_lines):
                    body.extend(render_math_block(code_lines))
                elif code_lang.strip().lower() in ("matlab", "python", "cpp", "c", "java"):
                    cleaned = []
                    for cl in code_lines:
                        cl = cl.replace("⋮", ":").replace("⋱", "..").replace("ℓ", "l").replace("∎", "□")
                        cleaned.append(cl)
                    body.append(r"\begin{mdcode}")
                    body.extend(cleaned)
                    body.append(r"\end{mdcode}")
                else:
                    body.extend(render_pseudo_block(code_lines))
            i += 1
            continue
        if in_code:
            code_lines.append(line); i += 1; continue

        if not stripped:
            flush_para(); i += 1; continue

        if stripped.startswith("|") and i + 1 < len(lines) and is_sep(lines[i + 1]):
            flush_para()
            rows = [split_row(lines[i])]
            i += 2
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(split_row(lines[i])); i += 1
            body.extend(table_latex(rows)); continue

        m = re.match(r"^(#{1,6})\s+(.*)$", stripped)
        if m:
            flush_para()
            level = len(m.group(1)); content = inline(m.group(2).strip())
            if level == 1 and title is None:
                title = content
            elif level == 1:
                body.append(r"\section*{" + content + "}")
            else:
                cmd = {2: "section", 3: "subsection", 4: "subsubsection"}.get(level, "paragraph")
                body.append("\\" + cmd + "{" + content + "}")
            i += 1; continue

        if re.fullmatch(r"-{3,}|\*{3,}", stripped):
            flush_para()
            body.append(r"\par\noindent\rule{\linewidth}{0.35pt}\par")
            i += 1; continue

        if line.lstrip().startswith(">"):
            flush_para()
            q = []
            while i < len(lines) and lines[i].lstrip().startswith(">"):
                t = lines[i].lstrip()[1:].strip()
                if t:
                    q.append(inline(t))
                i += 1
            if q:
                body.append(r"\begin{mdquote}")
                body.append((r"\\" + "\n").join(q))
                body.append(r"\end{mdquote}")
            continue

        m = re.match(r"^(\s*)[-*+]\s+(.*)$", line)
        if m:
            flush_para()
            level = len(m.group(1).replace("\t", "  ")) // 2
            body.append(r"\par\noindent\hspace*{%.1fem}\textbullet\ %s\par" % (0.6 * level, inline(m.group(2))))
            i += 1; continue
        m = re.match(r"^(\s*)(\d+)\.\s+(.*)$", line)
        if m:
            flush_para()
            level = len(m.group(1).replace("\t", "  ")) // 2
            body.append(r"\par\noindent\hspace*{%.1fem}%s.\ %s\par" % (0.6 * level, m.group(2), inline(m.group(3))))
            i += 1; continue

        para.append(line.strip()); i += 1

    flush_para()
    if title is None:
        title = md.stem
    tex = PRE + "\n\\title{" + title + "}\n\\author{}\n\\date{}\n\\begin{document}\n\\maketitle\n\\thispagestyle{empty}\n\\tableofcontents\n\\clearpage\n"
    tex += "\n".join(body)
    tex += "\n\\end{document}\n"
    return title, tex

def compile_tex(tex_path: Path):
    outdir = tex_path.parent
    for _ in range(2):
        r = subprocess.run(
            ["xelatex", "-synctex=0", "-interaction=nonstopmode", "-file-line-error", tex_path.name],
            cwd=str(outdir), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            encoding="utf-8", errors="replace"
        )
        if r.returncode != 0:
            log = tex_path.with_suffix(".log")
            tail = log.read_text(encoding="utf-8", errors="ignore")[-2500:] if log.exists() else r.stdout[-2500:]
            return False, tail
    log = tex_path.with_suffix(".log")
    missing = []
    if log.exists():
        txt = log.read_text(encoding="utf-8", errors="ignore")
        for line in txt.splitlines():
            if "Missing character" in line or "Overfull" in line:
                missing.append(line)
    return True, missing

def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    tex_only = "--tex-only" in sys.argv
    if args:
        files = [Path(a) if Path(a).is_absolute() else ROOT / a for a in args]
    else:
        files = []
        for p in ROOT.rglob("*.md"):
            if any(part in EXCLUDE_DIRS for part in p.parts):
                continue
            files.append(p)
        files.sort()
    ok = 0; fail = 0; warns = []
    for md in files:
        rel = md.relative_to(ROOT)
        outdir = OUT_ROOT / rel.parent
        outdir.mkdir(parents=True, exist_ok=True)
        tex_path = outdir / (md.stem + ".tex")
        title, tex = convert(md)
        tex_path.write_text(tex, encoding="utf-8")
        if tex_only:
            print("TEX", rel); continue
        good, info = compile_tex(tex_path)
        if good:
            ok += 1
            if info:
                warns.append((rel, len(info), info[:3]))
            print("OK ", rel)
        else:
            fail += 1
            print("FAIL", rel); print(info[:1200])
    print("done: ok=%d fail=%d" % (ok, fail))
    for rel, n, lines in warns:
        print("WARN %d issues in %s: %s" % (n, rel, "; ".join(lines)[:260]))

if __name__ == "__main__":
    main()
