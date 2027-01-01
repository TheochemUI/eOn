# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

import copy
import json
from datetime import datetime

project = "eOn"
author = "the eOn developers"
copyright = f"{datetime.now().date().year}, {author}"
try:
    import tomllib

    with open("../../pyproject.toml", "rb") as f:
        release = tomllib.load(f)["project"]["version"]
except Exception:
    release = "0.0.0"

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    "myst_nb",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.intersphinx",
    "sphinx.ext.todo",
    "sphinx.ext.githubpages",
    "sphinx.ext.viewcode",
    "sphinx_togglebutton",
    "sphinx_favicon",
    "sphinx_contributors",
    "sphinx_copybutton",
    "sphinx_design",
    "sphinxcontrib.spelling",
    "sphinxcontrib.autodoc_pydantic",
    "sphinxcontrib.bibtex",
    "sphinx_sitemap",
    "autodoc2",
]

# pyeonclient pure-Python modules (steps, ase_bridge, bridge) for automodule.
# Mock the nanobind extension when docs build without a compiled wheel.
autodoc_mock_imports = ["pyeonclient._core"]
import sys
from pathlib import Path as _Path

_pyeon_src = _Path(__file__).resolve().parents[2] / "client" / "python"
if _pyeon_src.is_dir():
    sys.path.insert(0, str(_pyeon_src))

sitemap_show_lastmod = True
sitemap_url_scheme = "{link}"
sitemap_excludes = ["search.html", "genindex.html", "404.html"]

bibtex_bibfiles = ["bibtex/eonDocs.bib", "bibtex/instanton.bib"]

intersphinx_mapping = {
    "python": ("https://docs.python.org/3/", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
}

myst_enable_extensions = [
    "deflist",
    "fieldlist",
]

# CI sets NB_EXECUTION_MODE=cache (still executes on miss; faster reruns).
# Local/default remains "force" so authors always see live notebook output.
import os as _os
from pathlib import Path as _Path

nb_execution_mode = _os.environ.get("NB_EXECUTION_MODE", "force")
nb_execution_timeout = 600
nb_execution_raise_on_error = False
nb_execution_show_tb = True
# Persist myst-nb execution results under docs/source for actions/cache restore.
nb_execution_cache_path = str(_Path(__file__).resolve().parent / ".jupyter_cache")

templates_path = ["_templates"]
exclude_patterns = [
    ".jupyter_cache",
    ".jupyter_cache/**",
]

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "shibuya"
html_title = "eOn"
html_static_path = ["_static"]
# Shibuya drops sphinx_favicon's metatags, so set the theme favicon too.
html_favicon = "_static/favicons/favicon.ico"
# robots.txt, llms.txt, llms-full.txt, and config.ini JSON Schema, copied to the HTML root.
html_extra_path = ["_extra"]
html_css_files = ["custom.css"]
html_js_files = [("sota-agent.js", {"defer": "defer"})]
html_baseurl = _os.environ.get("EON_DOCS_BASE_URL", "https://eondocs.org/")

html_context = {
    "source_type": "github",
    "source_user": "TheochemUI",
    "source_repo": "eOn",
    "source_version": _os.environ.get("EON_DOCS_SOURCE_VERSION", "main"),
    "source_docs_path": "/docs/source/",
}

html_theme_options = {
    "github_url": "https://github.com/TheochemUI/eOn",
    "accent_color": "teal",
    "dark_code": True,
    "globaltoc_expand_depth": 2,
    "nav_links": [
        {
            "title": "C++ API",
            "url": "/api-cpp/index.html",
            "resource": True,
        },
        {
            "title": "Ecosystem",
            "children": [
                {
                    "title": "Research Portal",
                    "url": "https://research.rgoswami.me/software/",
                    "summary": "Software portfolio, adoption stats, and papers",
                    "external": True,
                },
                {
                    "title": "SciMap",
                    "url": "https://scimap.rgoswami.me/",
                    "summary": "Interactive research and software map",
                    "external": True,
                },
                {
                    "title": "GPRidge",
                    "url": "https://gpridge.rgoswami.me/",
                    "summary": "Gaussian-process surrogate saddle-point acceleration",
                    "external": True,
                },
                {
                    "title": "rgpot",
                    "url": "https://rgpot.rgoswami.me/",
                    "summary": "Potential-energy library and Cap'n Proto RPC server",
                    "external": True,
                },
                {
                    "title": "rgsafemath",
                    "url": "https://rgsafemath.rgoswami.me/",
                    "summary": "Certified IEEE-754 kernels and Q16.112 Ozaki-II GEMM",
                    "external": True,
                },
                {
                    "title": "d-SEAMS",
                    "url": "https://docs.dseams.info/",
                    "summary": "Deferred structural elucidation for molecular trajectories",
                    "external": True,
                },
                {
                    "title": "rgpycrumbs",
                    "url": "https://rgpycrumbs.rgoswami.me/",
                    "summary": "Python helpers for eOn workflows",
                    "external": True,
                },
                {
                    "title": "chemparseplot",
                    "url": "https://chemparseplot.rgoswami.me/",
                    "summary": "Parsing and plotting for computational chemistry",
                    "external": True,
                },
                {
                    "title": "anneal",
                    "url": "https://anneal.rgoswami.me/",
                    "summary": "Bound-constrained global optimization and simulated annealing in Rust",
                    "external": True,
                },
                {
                    "title": "rsx-rs",
                    "url": "https://rsx.rgoswami.me/",
                    "summary": "Exact Gram and certified statistical genetics kernels",
                    "external": True,
                },
            ],
        },
    ],
    # Shibuya passes these to pathto(), so they are relative to the site root.
    "light_logo": "_static/logo/eon_v3_light.svg",
    "dark_logo": "_static/logo/eon_v3_dark.svg",
}

# Each configuration model is a field list, in class order, with its default.
autodoc_pydantic_model_show_json = False
autodoc_pydantic_model_show_config_summary = False
autodoc_pydantic_model_show_validator_summary = False
autodoc_pydantic_model_show_validator_members = False
autodoc_pydantic_model_hide_paramlist = True
autodoc_pydantic_model_show_field_summary = True
autodoc_pydantic_model_summary_list_order = "bysource"
autodoc_pydantic_model_member_order = "bysource"
autodoc_pydantic_field_list_validators = False

# The PDF is a manual: logo and title centered, no blank verso, no wrap arrows.
latex_engine = "xelatex"
latex_logo = "_static/favicons/android-chrome-512x512.png"
latex_elements = {
    "extraclassoptions": "openany",
    "fncychap": "",
    "sphinxsetup": (
        r"verbatimvisiblespace=\mbox{}, "
        r"verbatimcontinued=\mbox{}, "
        r"verbatimhintsturnover=false"
    ),
    "preamble": r"""
\makeatletter
\renewcommand{\sphinxmaketitle}{%
  \let\sphinxrestorepageanchorsetting\relax
  \ifHy@pageanchor\def\sphinxrestorepageanchorsetting{\Hy@pageanchortrue}\fi
  \hypersetup{pageanchor=false}%
  \begin{titlepage}%
    \let\footnotesize\small
    \let\footnoterule\relax
    \begingroup
      \def\endgraf{ }\def\and{\& }%
      \pdfstringdefDisableCommands{\def\\{, }}%
      \hypersetup{pdfauthor={\@author}, pdftitle={\@title}}%
    \endgroup
    \vspace*{1.6cm}%
    \begin{center}%
      \sphinxincludegraphics[height=3.2cm]{android-chrome-512x512.png}\par
      \vspace{1.2cm}%
      {\py@HeaderFamily\Huge \@title \par}
      \vspace{0.45cm}%
      {\large long timescale dynamics software \par}
      \vspace{0.7cm}%
      {\itshape\large \py@release \releaseinfo \par}
      \vspace{1.4cm}%
      {\Large
        \begin{tabular}[t]{c}
          \@author
        \end{tabular}\kern-\tabcolsep \par}
      \vfill
      {\large \@date \par}
      \py@authoraddress \par
    \end{center}%
    \@thanks
  \end{titlepage}%
  \setcounter{footnote}{0}%
  \let\thanks\relax\let\maketitle\relax
  \clearpage
  \ifdefined\sphinxbackoftitlepage\sphinxbackoftitlepage\fi
  \if@openright\cleardoublepage\else\clearpage\fi
  \sphinxrestorepageanchorsetting
}
\makeatother
""",
}

# --- Plugin options -------------------------------------------------

# --- autodoc2 options
autodoc2_render_plugin = "myst"
autodoc2_packages = [
    {
        "path": f"../../{project.lower()}",
        # `eon.version` is the version string on the package. The generated
        # module uses that same full name, so a second record is a collision.
        # Test scripts are not the Python API.
        "exclude_dirs": [
            "__pycache__",
            "tests",
        ],
        "exclude_files": [
            "*schema*",
            "version.py",
            "test.py",
        ],
    }
]
autodoc2_hidden_objects = ["dunder", "private", "inherited"]

# ----- sphinx_favicon options

favicons = [
    "favicons/favicon-16x16.png",
    "favicons/favicon-32x32.png",
    "favicons/favicon.ico",
    "favicons/android-chrome-192x192.png",
    "favicons/android-chrome-512x512.png",
    "favicons/apple-touch-icon.png",
    "favicons/site.webmanifest",
]


# --- Generated figures (JSON SSoT → SVG at build time) ---------------------
def _generate_docs_figures(app):
    """Build metatomic backend benchmark figure from committed JSON."""
    import sys

    from sphinx.util import logging as _sphinx_logging

    log = _sphinx_logging.getLogger(__name__)
    repo = _Path(__file__).resolve().parents[2]
    scripts = repo / "scripts"
    if str(scripts) not in sys.path:
        sys.path.insert(0, str(scripts))
    try:
        from plot_metatomic_backend_bench import generate_docs_assets
    except Exception as exc:  # pragma: no cover
        log.warning("metatomic backend figure not generated: %s", exc)
        return
    json_path = repo / "docs/source/fig/data/metatomic_backend_bench.json"
    if not json_path.is_file():
        log.warning("missing benchmark JSON: %s", json_path)
        return
    try:
        svg, table = generate_docs_assets(json_path)
        log.info("generated %s", svg)
        log.info("generated %s", table)
    except Exception as exc:
        log.warning("metatomic backend figure failed: %s", exc)


_SITE_DESCRIPTION = (
    "Long-timescale atomistic kinetics, adaptive kinetic Monte Carlo (aKMC), "
    "nudged elastic band (NEB), and saddle-point searches."
)
_ROHIT_PERSON = {
    "@type": "Person",
    "@id": "https://research.rgoswami.me/#person",
    "name": "Rohit Goswami",
    "url": "https://research.rgoswami.me/",
    "identifier": "https://orcid.org/0000-0002-2393-8056",
    "sameAs": [
        "https://rgoswami.me/",
        "https://research.rgoswami.me/",
        "https://orcid.org/0000-0002-2393-8056",
        "https://github.com/HaoZeke",
        "https://scholar.google.com/citations?user=36gIdJMAAAAJ",
        "https://bsky.app/profile/rgoswami.me",
    ],
}


def _clip_description(text, limit=155):
    clean = " ".join(text.split())
    if len(clean) <= limit:
        return clean
    cut = clean[: limit - 3].rsplit(" ", 1)[0]
    return (cut or clean[: limit - 3]).rstrip(" ,;:-") + "..."


def _extract_description(context, doctree):
    meta = context.get("meta") or {}
    if isinstance(meta, dict) and meta.get("description"):
        return _clip_description(str(meta["description"]))
    if doctree is not None:
        from docutils import nodes

        for node in doctree.findall(nodes.paragraph):
            parent = node.parent
            if parent is not None and parent.tagname in ("entry", "footnote"):
                continue
            text = " ".join(node.astext().split())
            if len(text) >= 24:
                return _clip_description(text)
    return _SITE_DESCRIPTION


def _canonical_url(base, pagename):
    root = base if base.endswith("/") else base + "/"
    if pagename in ("", "index"):
        return root
    return f"{root}{pagename}.html"


def _build_seo_jsonld(baseurl):
    root = baseurl if baseurl.endswith("/") else baseurl + "/"
    graph = [
        copy.deepcopy(_ROHIT_PERSON),
        {
            "@type": "SoftwareSourceCode",
            "@id": f"{root}#software",
            "name": "eOn",
            "description": _SITE_DESCRIPTION,
            "version": release,
            "url": root,
            "codeRepository": "https://github.com/TheochemUI/eOn",
            "license": "https://spdx.org/licenses/BSD-3-Clause",
            "identifier": "https://doi.org/10.5281/zenodo.18529495",
            "programmingLanguage": ["C++", "Python", "Fortran", "C"],
            "author": [
                {"@id": "https://research.rgoswami.me/#person"},
                {"@type": "Person", "name": "Sam Chill"},
                {"@type": "Person", "name": "Graeme Henkelman"},
                {"@type": "Person", "name": "Hannes Jonsson"},
            ],
            "sameAs": [
                "https://github.com/TheochemUI/eOn",
                "https://pypi.org/project/eon-akmc/",
                "https://pypi.org/project/pyeonclient/",
                "https://doi.org/10.5281/zenodo.18529495",
            ],
            "citation": [
                {"@id": "https://doi.org/10.1088/0965-0393/22/5/055002"},
                {"@id": "https://doi.org/10.1021/acs.jctc.5c00866"},
            ],
        },
        {
            "@type": "ScholarlyArticle",
            "@id": "https://doi.org/10.1088/0965-0393/22/5/055002",
            "headline": "EON: software for long time simulations of atomic scale systems",
            "datePublished": "2014",
            "identifier": "https://doi.org/10.1088/0965-0393/22/5/055002",
            "url": "https://doi.org/10.1088/0965-0393/22/5/055002",
            "isPartOf": {
                "@type": "Periodical",
                "name": "Modelling and Simulation in Materials Science and Engineering",
            },
        },
        {
            "@type": "ScholarlyArticle",
            "@id": "https://doi.org/10.1021/acs.jctc.5c00866",
            "headline": "Efficient Implementation of Gaussian Process Regression Accelerated Saddle Point Searches with Application to Molecular Reactions",
            "datePublished": "2025",
            "identifier": "https://doi.org/10.1021/acs.jctc.5c00866",
            "url": "https://doi.org/10.1021/acs.jctc.5c00866",
            "author": [{"@id": "https://research.rgoswami.me/#person"}],
            "isPartOf": {
                "@type": "Periodical",
                "name": "Journal of Chemical Theory and Computation",
            },
        },
    ]
    payload = json.dumps(
        {"@context": "https://schema.org", "@graph": graph},
        ensure_ascii=True,
        separators=(",", ":"),
    )
    return payload.replace("<", "\\u003c")


def _keep_local_page_actions(app, pagename, templatename, context, doctree):
    """Keep the theme's copy and source actions local to the manual and inject SEO metadata."""
    for option in context:
        if option.startswith("theme_open_in_"):
            context[option] = False

    baseurl = app.config.html_baseurl or "https://eondocs.org/"
    root = baseurl if baseurl.endswith("/") else baseurl + "/"
    title = context.get("title") or project
    context["seo_title"] = project if pagename == "index" else f"{title} | {project}"
    context["seo_description"] = _extract_description(context, doctree)
    context["seo_url"] = _canonical_url(root, pagename)
    context["seo_image"] = f"{root}_static/og-card.png"
    context["seo_jsonld"] = _build_seo_jsonld(root)


def _generate_line_integral_tables(app):
    """Build the CuH2 line-integral tables and quoted numbers from CSV."""
    import sys

    scripts = _Path(__file__).resolve().parents[2] / "scripts"
    if str(scripts) not in sys.path:
        sys.path.insert(0, str(scripts))
    from line_integral_cuh2_tables import generate_docs_assets

    generate_docs_assets()


def _finalize_sota_output(app, exception):
    """Strip external Google Fonts links and stage Netlify _headers and /.well-known."""
    if exception is not None:
        return
    import re
    import shutil

    outdir = _Path(app.outdir)
    gfonts_link = re.compile(
        r'<link\b[^>]*href=["\']https?://fonts\.(?:googleapis|gstatic)\.com[^"\']*["\'][^>]*>\s*',
        re.IGNORECASE,
    )
    for html_file in outdir.rglob("*.html"):
        text = html_file.read_text(encoding="utf-8", errors="ignore")
        cleaned = gfonts_link.sub("", text)
        if cleaned != text:
            html_file.write_text(cleaned, encoding="utf-8")

    extra_dir = _Path(app.srcdir) / "_extra"
    headers = extra_dir / "_headers"
    if headers.is_file():
        shutil.copy2(headers, outdir / "_headers")
    well_known = extra_dir / ".well-known"
    if well_known.is_dir():
        for src in well_known.rglob("*"):
            if src.is_file():
                dst = outdir / ".well-known" / src.relative_to(well_known)
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst)


def setup(app):
    app.connect("builder-inited", _generate_docs_figures)
    app.connect("html-page-context", _keep_local_page_actions)
    app.connect("builder-inited", _generate_line_integral_tables)
    app.connect("build-finished", _finalize_sota_output)
