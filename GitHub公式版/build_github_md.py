# -*- coding: utf-8 -*-
"""把源笔记（纯文本/Unicode 公式）转成 GitHub MathJax 可渲染的 Markdown。

复用 LaTeX版/build_latex.py 的公式识别规则，保证与 LaTeX 版公式口径一致。
只读取源 .md，输出到 GitHub公式版/，不改动任何源文件。

用法：
    python GitHub公式版/build_github_md.py              # 转换全部 30 份
    python GitHub公式版/build_github_md.py --check      # 只校验，不写文件
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT_ROOT = ROOT / "GitHub公式版"
sys.path.insert(0, str(ROOT / "LaTeX版"))
import build_latex as B  # noqa: E402


def source_list():
    """按 00_全部笔记目录.tex 中的 30 条清单确定要转换的源 .md。"""
    s = (ROOT / "00_全部笔记目录.tex").read_text(encoding="utf-8")
    return [Path(m.group(1) + ".md") for m in
            re.finditer(r"\\href\{run:LaTeX版/(.+?)\.pdf\}", s)]


SYM = {
    "∑": r"\sum", "∏": r"\prod", "∫": r"\int", "∬": r"\iint", "∭": r"\iiint",
    "≤": r"\le", "≥": r"\ge", "≠": r"\ne", "≈": r"\approx",
    "≃": r"\simeq", "≅": r"\cong", "≍": r"\asymp", "≪": r"\ll", "≫": r"\gg",
    "≺": r"\prec", "≻": r"\succ", "≼": r"\preccurlyeq", "≽": r"\succcurlyeq",
    "⊂": r"\subset", "⊆": r"\subseteq", "⊃": r"\supset", "⊇": r"\supseteq",
    "∈": r"\in", "∉": r"\notin", "∅": r"\varnothing",
    "→": r"\to", "←": r"\gets", "↔": r"\leftrightarrow", "⇒": r"\Rightarrow",
    "⇔": r"\Leftrightarrow", "↦": r"\mapsto", "↑": r"\uparrow", "↓": r"\downarrow",
    "∀": r"\forall", "∃": r"\exists", "∄": r"\nexists", "∞": r"\infty",
    "±": r"\pm", "∓": r"\mp", "×": r"\times", "·": r"\cdot", "÷": r"\div",
    "∂": r"\partial", "∇": r"\nabla", "∩": r"\cap", "∪": r"\cup",
    "⊕": r"\oplus", "⊗": r"\otimes", "⊥": r"\perp", "⟂": r"\perp",
    "‖": r"\|", "⟨": r"\langle", "⟩": r"\rangle", "°": r"^{\circ}",
    "′": r"'", "″": r"''", "⋯": r"\cdots", "…": r"\ldots",
    "⋮": r"\vdots", "⋱": r"\ddots", "∎": r"\blacksquare",
    "ℓ": r"\ell", "ℕ": r"\mathbb{N}", "ℤ": r"\mathbb{Z}",
    "ℚ": r"\mathbb{Q}", "ℝ": r"\mathbb{R}", "ℂ": r"\mathbb{C}",
}
GREEK = {
    "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon",
    "ϵ": "varepsilon", "ζ": "zeta", "η": "eta", "θ": "theta",
    "ϑ": "vartheta", "ι": "iota", "κ": "kappa", "λ": "lambda", "μ": "mu",
    "ν": "nu", "ξ": "xi", "π": "pi", "ϖ": "varpi", "ρ": "rho",
    "ς": "varsigma", "σ": "sigma", "τ": "tau", "υ": "upsilon",
    "φ": "phi", "ϕ": "varphi", "χ": "chi", "ψ": "psi", "ω": "omega",
    "Γ": "Gamma", "Δ": "Delta", "Θ": "Theta", "Λ": "Lambda", "Ξ": "Xi",
    "Π": "Pi", "Σ": "Sigma", "Υ": "Upsilon", "Φ": "Phi", "Ψ": "Psi",
    "Ω": "Omega",
}
SYM.update({k: "\\" + v for k, v in GREEK.items()})


def unicode_to_latex(s: str) -> str:
    """逐字符替换 Unicode 数学符号；命令后紧跟英文字母时补空格，避免命令粘连。"""
    out = []
    i, n = 0, len(s)
    while i < n:
        ch = s[i]
        rep = SYM.get(ch)
        if rep is None:
            out.append(ch)
        else:
            out.append(rep)
            nxt = s[i + 1:i + 2]
            if rep[-1].isalpha() and nxt.isascii() and nxt.isalpha():
                out.append(" ")
        i += 1
    return "".join(out)


def math_conv(s: str) -> str:
    """复用 build_latex 的纯文本公式解析，再把 Unicode 数学符号转为 LaTeX 命令。"""
    return unicode_to_latex(B.plain_to_math(s))


def looks_like_math(raw: str) -> bool:
    if B.looks_like_math(raw):
        return True
    if any("\u4e00" <= ch <= "\u9fff" for ch in raw):
        return False
    return ("°" in raw or any(ch in B.PRE_ACC for ch in raw)
            or any(ch in GREEK for ch in raw))


def md_inline(text: str) -> str:
    """行内：反引号内公式与裸简单数学符号 -> $...$，其余保持原样。"""
    codes = []
    def repl_code(m):
        codes.append(m.group(1))
        return "\x00%d\x00" % (len(codes) - 1)
    text = re.sub(r"`([^`]*)`", repl_code, text)

    extra = []
    def repl_math(m):
        extra.append(m.group(0))
        return "\x01%d\x01" % (len(extra) - 1)
    text = B.SIMPLE_MATH_RE.sub(repl_math, text)

    def restore(m):
        raw = codes[int(m.group(1))]
        if looks_like_math(raw):
            return "$" + math_conv(raw) + "$"
        return "`" + raw + "`"
    text = re.sub(r"\x00(\d+)\x00", restore, text)

    def restore_math(m):
        return "$" + math_conv(extra[int(m.group(1))]) + "$"
    text = re.sub(r"\x01(\d+)\x01", restore_math, text)
    return text


def render_math_display(lines):
    """无语言代码块判定为数学块时，按空行与长度切分为 $$...$$。"""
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
            rows = [math_conv(r) for r in chunk[s:s + 8] if r.strip()]
            if not rows:
                continue
            if len(rows) == 1:
                out.append("$$" + rows[0] + "$$")
            else:
                out.append("$$\\begin{gathered}\n" + " \\\\\n".join(rows) + "\n\\end{gathered}$$")
            out.append("")
    return out


FLOW_CHARS = set("↘↙↖↓↑★✓✗├│└┌┐─▼")


def is_display_math(lang, lines) -> bool:
    """排除流程图/ASCII 树状图块，只把真正的推导块转为 $$ 公式。"""
    if not B.is_math_block(lang, lines):
        return False
    txt = "\n".join(lines)
    if "§" in txt:
        return False
    return not any(ch in txt for ch in FLOW_CHARS)


def convert(text: str) -> str:
    lines = text.splitlines()
    out = []
    in_code = False
    code_lang = ""
    code_lines = []

    for line in lines:
        stripped = line.strip()
        if line.startswith("```"):
            if not in_code:
                in_code = True
                code_lang = line[3:].strip()
                code_lines = []
            else:
                in_code = False
                if is_display_math(code_lang, code_lines):
                    out.extend(render_math_display(code_lines))
                else:
                    out.append("```" + code_lang)
                    out.extend(code_lines)
                    out.append("```")
            continue
        if in_code:
            code_lines.append(line)
            continue

        if (stripped.startswith("|") and stripped.endswith("|")
                and re.match(r"^\|[\s:|-]+\|$", stripped)):
            out.append(line)
            continue
        if stripped.startswith("|"):
            cells = B.split_row(line)
            out.append("| " + " | ".join(md_inline(c) for c in cells) + " |")
            continue

        out.append(md_inline(line))
    return "\n".join(out).rstrip() + "\n"


def check_math_delimiters(text: str, rel: Path):
    """简单校验行内 $ 与 $$ 配对，排除代码块内的内容。"""
    in_code = False
    problems = []
    for i, line in enumerate(text.splitlines(), 1):
        if line.startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            continue
        if line.strip().startswith("$$") and line.strip().endswith("$$"):
            continue
        # 单行内的 $ 应成对（不跨行）
        if line.count("$") % 2:
            problems.append((i, line.count("$")))
    return problems


def main():
    check_only = "--check" in sys.argv
    files = source_list()
    total = 0
    for rel in files:
        src = ROOT / rel
        text = src.read_text(encoding="utf-8")
        converted = convert(text)
        bad = check_math_delimiters(converted, rel)
        if bad:
            print("BAD $", rel, bad[:5])
        if not check_only:
            dst = OUT_ROOT / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_text(converted, encoding="utf-8")
        total += 1
        print("OK ", rel, "inline=$:%d display=$$:%d" %
              (converted.replace("$$", "").count("$") // 2, converted.count("$$") // 2))
    print("done:", total, "check_only=", check_only)


if __name__ == "__main__":
    main()
