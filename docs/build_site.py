"""Build the project page from README.md, in the layout of nirbhik-cell.github.io.

The page is served from https://nirbhik-cell.github.io/TDSE-simulator/, the same origin as the
main site, so it loads the main site's stylesheet, fonts, scripts and KaTeX from /assets/...
and picks up the same theme, navigation and dark/light toggle.

Usage:
    pip install markdown pygments
    python docs/build_site.py                      # writes site/index.html, for deployment
    ASSET_BASE=https://nirbhik-cell.github.io python docs/build_site.py   # for local preview

The README is the single source: math is written as $...$ and $$...$$ there and converted
to the \\( \\) and \\[ \\] delimiters the main site's math.js expects.
"""

import html
import os
import re
import sys

import markdown

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.environ.get("ASSET_BASE", "").rstrip("/")  # "" means root-relative (same origin)
REPO = "https://github.com/nirbhik-cell/TDSE-simulator"
SITE = "https://nirbhik-cell.github.io"
PAGE_URL = SITE + "/TDSE-simulator/"
TITLE = "TDSE-simulator"

src = open(os.path.join(ROOT, "README.md"), encoding="utf-8").read()

# ---- cut the parts the page replaces (title, badges, contents list) -------------------------
m = re.search(r"^\*\*(Tested numerical solvers[^\n]*)\*\*\s*$", src, re.M)
if not m:
    sys.exit("README tagline not found")
lede = m.group(1)
body = src[m.end():]
body = re.sub(r"\n## Contents\n.*?\n---\n", "\n", body, count=1, flags=re.S)

# ---- protect math from the markdown parser -------------------------------------------------
maths = []
TOKEN = re.compile(
    r"(?P<code>```.*?```|`[^`\n]*`)"        # code is left alone
    r"|\$\$(?P<disp>.+?)\$\$"
    r"|\$(?P<inl>(?!\s)[^$\n]+?(?<!\s))\$",
    re.S,
)


def protect(match):
    if match.group("code") is not None:
        return match.group(0)
    if match.group("disp") is not None:
        maths.append(("disp", match.group("disp").strip()))
        return "\n\nzzmath%dzz\n\n" % (len(maths) - 1)
    maths.append(("inl", match.group("inl")))
    return "zzmath%dzz" % (len(maths) - 1)


body = TOKEN.sub(protect, body)


# ---- markdown -> html ----------------------------------------------------------------------
def slugify(value, sep):
    """Match GitHub's heading anchors so the README's own #links keep working."""
    value = re.sub(r"[^\w\- ]", "", value.strip().lower())
    return value.replace(" ", sep)


md = markdown.Markdown(
    extensions=["tables", "fenced_code", "toc", "codehilite", "sane_lists"],
    extension_configs={
        "toc": {"slugify": slugify, "permalink": "#", "permalink_title": "Link to this section"},
        "codehilite": {"css_class": "codehilite", "guess_lang": False},
    },
)
content = md.convert(body)

# ---- restore math with the delimiters math.js renders ---------------------------------------


def restore(match):
    kind, tex = maths[int(match.group(1))]
    tex = html.escape(tex, quote=False)
    if kind == "disp":
        return '<div class="arithmatex">\\[\n%s\n\\]</div>' % tex
    return '<span class="arithmatex">\\(%s\\)</span>' % tex


content = re.sub(r"<p>zzmath(\d+)zz</p>", restore, content)   # display math sits in its own paragraph
content = re.sub(r"zzmath(\d+)zz", restore, content)

# ---- links: files in the repo go to GitHub; figures are published next to the page ------------
content = re.sub(
    r'href="((?:tests|src|examples|docs)/[^"]*|LICENSE)"',
    lambda m_: 'href="%s/blob/main/%s"' % (REPO, m_.group(1)),
    content,
)

# ---- table of contents from the h2 headings ----------------------------------------------------
heads = re.findall(r'<h2 id="([^"]+)">(.*?)<a class="headerlink"', content, re.S)
toc = "".join(
    '<li><a href="#%s">%s</a></li>' % (i, re.sub(r"^\d+\.\s*", "", re.sub(r"<[^>]+>", "", t).strip()))
    for i, t in heads
)

abstract = re.search(r"<h2 id=\"abstract\">.*?</h2>\s*<p>(.*?)</p>", content, re.S)
description = re.sub(r"<[^>]+>|\s+", " ", abstract.group(1))[:200].strip() if abstract else lede

A = BASE  # prefix for the main site's assets

page = f"""<!doctype html>
<html lang="en" data-theme="dark">
  <head>
    <meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>{TITLE} | Nirbhik Gupta</title>
    <meta name="description" content="{html.escape(lede, quote=True)}">
    <meta name="color-scheme" content="dark light">
    <meta name="theme-color" content="#07090b">
    <link rel="canonical" href="{PAGE_URL}">
    <meta property="og:site_name" content="Nirbhik Gupta">
    <meta property="og:title" content="{TITLE}">
    <meta property="og:description" content="{html.escape(lede, quote=True)}">
    <meta property="og:url" content="{PAGE_URL}">
    <meta property="og:type" content="article">
    <meta property="og:image" content="{PAGE_URL}figures/textbook_systems.png">
    <link rel="icon" href="{A}/assets/images/favicon.svg" type="image/svg+xml">
    <script>
      (function () {{
        var root = document.documentElement;
        try {{
          var saved = localStorage.getItem("theme");
          root.dataset.theme = saved === "light" || saved === "dark"
            ? saved
            : (matchMedia("(prefers-color-scheme: light)").matches ? "light" : "dark");
          var tc = document.querySelector('meta[name="theme-color"]');
          if (tc && root.dataset.theme === "light") tc.setAttribute("content", "#f4f1e8");
        }} catch (e) {{}}
        root.classList.add("js");
      }})();
    </script>
    <link rel="preload" href="{A}/assets/fonts/newsreader-var.woff2" as="font" type="font/woff2" crossorigin>
    <link rel="preload" href="{A}/assets/fonts/jetbrains-mono-var.woff2" as="font" type="font/woff2" crossorigin>
    <link rel="stylesheet" href="{A}/assets/css/main.css">
    <link rel="stylesheet" href="{A}/assets/vendor/katex/katex.min.css">
    <style>
      /* project page extras that the main stylesheet does not cover */
      .article__body table img {{ margin: 0; border: 0; }}
      .article__body .arithmatex {{ overflow-x: auto; }}
      .article__body div.arithmatex {{ margin: 1.2rem 0; }}
      .article__body .katex {{ font-size: 1.02em; }}
      .article__body div.arithmatex .katex {{ font-size: 0.95em; }}
    </style>
  </head>
  <body>
    <a class="skip-link" href="#main">Skip to content</a>
    <div class="sweep" aria-hidden="true"></div>
    <div class="shell">
      <header class="rail" id="rail">
        <div class="rail__bar">
          <a class="wordmark" href="/" aria-label="Nirbhik Gupta, home">Nirbhik Gupta</a>
          <button class="menu-button" type="button" aria-expanded="false" aria-controls="site-nav">
            <span class="menu-button__label">Menu</span>
          </button>
        </div>
        <div class="rail__panel" id="site-nav">
          <nav aria-label="Primary">
            <ul class="rail__group">
              <li><a class="rail__link" href="/projects/" aria-current="page">Projects &amp; Publications</a></li>
              <li><a class="rail__link" href="/blog/">Blog</a></li>
              <li><a class="rail__link" href="/cv/">CV</a></li>
              <li><a class="rail__link" href="/contact/">Contact</a></li>
            </ul>
          </nav>
          <div class="rail__foot">
            <button class="theme-toggle" type="button" role="switch" aria-checked="true" aria-label="Dark theme">
              <span class="switch" aria-hidden="true">
                <svg class="switch__icon switch__icon--sun" viewBox="0 0 24 24"><circle cx="12" cy="12" r="4"/><path d="M12 2v2M12 20v2M2 12h2M20 12h2M4.9 4.9l1.4 1.4M17.7 17.7l1.4 1.4M4.9 19.1l1.4-1.4M17.7 6.3l1.4-1.4"/></svg>
                <svg class="switch__icon switch__icon--moon" viewBox="0 0 24 24"><path d="M20 14.5A8 8 0 0 1 9.5 4a8 8 0 1 0 10.5 10.5Z"/></svg>
                <span class="switch__thumb"></span>
              </span>
              <span class="theme-toggle__label" aria-hidden="true">Dark</span>
            </button>
          </div>
        </div>
      </header>
      <div class="main">
        <main id="main" tabindex="-1">
<article class="article">
  <header class="article__header">
    <a class="back-link" href="/projects/">&larr; Back to projects</a>
    <p class="eyebrow">Project &middot; Python &middot; 2026</p>
    <h1>{TITLE}</h1>
    <p class="article__lede">{html.escape(lede)}</p>
    <p class="article__links"><a href="{REPO}" target="_blank" rel="noopener">Source on GitHub</a></p>
  </header>
  <nav class="toc" aria-labelledby="toc-title">
    <h2 id="toc-title">On this page</h2>
    <ol>{toc}</ol>
  </nav>
  <div class="article__body">
{content}
  </div>
</article>
        </main>
        <footer class="site-footer">
          <div class="site-footer__top">
            <p>Every solver here was checked against an exact answer first.</p>
            <ul class="social-links" aria-label="Contact links">
              <li><a class="social-link" href="https://www.github.com/nirbhik-cell" aria-label="GitHub" target="_blank" rel="noopener me">GitHub</a></li>
              <li><a class="social-link" href="https://www.linkedin.com/in/nirbhik-gupta" aria-label="LinkedIn" target="_blank" rel="noopener me">LinkedIn</a></li>
            </ul>
          </div>
          <div class="site-footer__base">
            <span>&copy; 2026 Nirbhik Gupta</span>
            <a class="to-top" href="#main">Back to top &uarr;</a>
          </div>
        </footer>
      </div>
    </div>
    <script src="{A}/assets/js/site.js" defer></script>
    <script src="{A}/assets/vendor/katex/katex.min.js" defer></script>
    <script src="{A}/assets/vendor/katex/auto-render.min.js" defer></script>
    <script src="{A}/assets/js/math.js" defer></script>
  </body>
</html>
"""

out_dir = os.path.join(ROOT, "site")
os.makedirs(out_dir, exist_ok=True)
with open(os.path.join(out_dir, "index.html"), "w", encoding="utf-8") as f:
    f.write(page)
print("wrote", os.path.join(out_dir, "index.html"), "with", len(maths), "math pieces,", len(heads), "sections")
