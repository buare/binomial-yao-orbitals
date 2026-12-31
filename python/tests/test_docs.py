"""說明文件：中英逐節對齊，站內連結、錨點與圖片都在。"""
import re
import unicodedata
from pathlib import Path
from urllib.parse import unquote

import pytest

ROOT = Path(__file__).parents[2]
PAIRS = [("README.md", "README.en.md"), ("THEORY.md", "THEORY.en.md"), ("PURPOSE.md", "PURPOSE.en.md")]
FILES = [f for pair in PAIRS for f in pair] + ["CHANGELOG.md"]


def text(name):
    return re.sub(r"(?ms)^```.*?^```$", "", (ROOT / name).read_text(encoding="utf-8"))


def headings(name):
    return [(len(m[1]), m[2]) for m in re.finditer(r"(?m)^(#{1,6}) (.*?)\s*$", text(name))]


def anchor(title):
    """GitHub 的錨點：小寫，空格變成 -，只留字母、數字、底線與 -。"""
    keep = lambda c: unicodedata.category(c)[0] in "LM" or unicodedata.category(c) in ("Nd", "Pc") or c == "-"
    return "".join("-" if c == " " else c if keep(c) else "" for c in title.lower())


@pytest.mark.parametrize("zh, en", PAIRS)
def test_same_structure(zh, en):
    assert [level for level, _ in headings(zh)] == [level for level, _ in headings(en)]
    rows = lambda name: [len(re.findall(r"(?<!\\)\|", l)) for l in text(name).split("\n") if l.startswith("|")]
    assert rows(zh) == rows(en)
    pictures = lambda name: [re.sub(r"_(zh|en)\.", ".", p) for p in re.findall(r"!\[[^\]]*\]\((docs/[^)]+)\)", text(name))]
    assert pictures(zh) == pictures(en)


@pytest.mark.parametrize("name", FILES)
def test_links_resolve(name):
    anchors = {f: {anchor(t) for _, t in headings(f)} for f in FILES}
    if name != "CHANGELOG.md":
        assert len(anchors[name]) == len(headings(name))                 # 標題不重複
    for link in re.findall(r"\]\(([^()\s]*(?:\([^()]*\)[^()\s]*)*)\)", text(name)):
        if link.startswith("http"):
            continue
        path, _, part = link.partition("#")
        target = path or name
        assert (ROOT / target).exists(), link
        assert not part or unquote(part) in anchors[target], link


def test_web_pages_stand_alone():
    """docs/ 直接當網站：不載入外部檔案，站內連結都在，README 的網址都有對應的檔。"""
    docs = ROOT / "docs"
    for page in [docs / "index.html", *sorted((docs / "pages").glob("*.html"))]:
        html = page.read_text(encoding="utf-8")
        assert 'name="viewport"' in html, page.name
        assert not re.search(r"<(?:script|img|iframe)[^>]*\ssrc=|<link[^>]*\shref=|@import|url\(\s*['\"]?http", html), page.name
        for link in re.findall(r'href="([^"$]+)"', html):
            if not link.startswith(("http", "#")):
                target = (page.parent / link.partition("#")[0]).resolve()
                assert (target / "index.html" if target.is_dir() else target).exists(), (page.name, link)
    home = (docs / "index.html").read_text(encoding="utf-8")                # 首頁是目錄，每一頁都列
    listed = set(re.findall(r'href="pages/([^"]+)"', home))
    assert listed == {p.name for p in (docs / "pages").glob("*.html")} - {"index.html"}
    assert "url=../" in (docs / "pages" / "index.html").read_text(encoding="utf-8")     # 舊網址轉回首頁
    for name in FILES:
        for path in re.findall(r"https://buare\.github\.io/binomial-yao-orbitals/([^)\s]*)", text(name)):
            target = docs / path
            assert (target / "index.html" if target.is_dir() else target).exists(), (name, path)
