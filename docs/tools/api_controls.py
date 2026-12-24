"""Give API readers the same controls as the Sphinx manual."""

import os
import re
import sys
from pathlib import Path
from urllib.parse import quote

from jinja2 import Environment, FileSystemLoader, StrictUndefined

PARTIALS = Path(__file__).resolve().parents[1] / "source" / "_templates" / "partials"
REDIRECT = re.compile(r"""<meta\b[^>]*http-equiv=["']?refresh\b""", re.I)


# The unconfigured scripts in the pinned theme do not identify this site.
THEME_SCRIPTS = re.compile(
    r'<!-- Antics analytics -->\s*'
    r'<script defer src="https://antics-api\.turtletech\.us/antics\.js"></script>\s*'
    r'<script>window\.antics=.*?</script>'
)


def publish(api: Path) -> None:
    templates = Environment(
        loader=FileSystemLoader(PARTIALS), autoescape=True, undefined=StrictUndefined
    )
    head = templates.get_template("reader-head.html").render(pagename=api.name)
    footer = templates.get_template("reader-controls.html")
    pages = 0
    for page in sorted(api.rglob("*.html")):
        html = page.read_text(encoding="utf-8")
        if page.name == "doxygen_crawl.html" or REDIRECT.search(html):
            continue
        if html.count("</head>") != 1 or html.count("</body>") != 1:
            raise ValueError(f"unexpected API page structure in {page}")
        html = THEME_SCRIPTS.sub("", html, count=1)
        if "antics.js" in html or 'class="manual-services"' in html:
            raise ValueError(f"duplicate reader controls in {page}")

        def pathto(asset: str, resource: int = 0, folder: Path = page.parent) -> str:
            target = api.parent / (asset if resource else asset + ".html")
            if not target.is_file():
                raise ValueError(f"missing Sphinx asset {asset}")
            return quote(Path(os.path.relpath(target, folder)).as_posix())

        controls = footer.render(pathto=pathto, pagename=api.name)
        # Tree views scroll inside the documentation pane.
        end = next(
            marker
            for marker in ("</div><!-- doc-content -->", "</main>", "<footer>", "</body>")
            if marker in html
        )
        html = html.replace("</head>", head + "</head>", 1)
        html = html.replace(end, "<footer>" + controls + "</footer>" + end, 1)
        page.write_text(html, encoding="utf-8")
        pages += 1
    if not pages:
        raise ValueError(f"no API pages found under {api}")
    print(f"Added reader controls to {pages} API pages")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("provide the generated API directories")
    for directory in sys.argv[1:]:
        publish(Path(directory).resolve())
