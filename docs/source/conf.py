"""MathematicsKit-style domain hubs, cross-links and executed example galleries."""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
import gallery_cache  # docs/gallery_cache.py

from earthsciencekit import __version__

project = "earthsciencekit"
author = "Charles Poli"
release = __version__
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.doctest",
    "sphinx.ext.viewcode",
    "sphinx_autodoc_typehints",
    "sphinx_gallery.gen_gallery",
    "sphinx_design",
    "jupyterlite_sphinx",
    "sphinx_sitemap",
    "sphinxext.opengraph",
]
napoleon_google_docstring = False
napoleon_numpy_docstring = True
autodoc_default_options = {"members": True, "undoc-members": False, "show-inheritance": True}
autodoc_typehints = "description"
templates_path = ["_templates"]
html_static_path = ["_static"]
html_css_files = ["earthsciencekit.css"]
html_theme = "pydata_sphinx_theme"
# sphinx_gallery_conf holds a function (the JupyterLite hook), so Sphinx cannot pickle it.
suppress_warnings = ["config.cache"]

# Search-engine metadata: sphinx-sitemap writes sitemap.xml with absolute
# URLs from html_baseurl, and sphinxext-opengraph adds a <meta
# name="description"> plus og:* link-preview tags from each page's text.
# html_baseurl also gives every page a <link rel="canonical">.
html_baseurl = "https://cpoli.github.io/earthsciencekit/"
html_title = project
sitemap_url_scheme = "{link}"
sitemap_excludes = [
    # Listed as the bare site root instead; see _homepage_at_site_root.
    "index.html",
    "search.html",
    "genindex.html",
    "py-modindex.html",
    "*sg_execution_times.html",
    "_modules/*",
    # Include-only fragments (card grids, nav strips), not standalone pages.
    "_generated/grid_*",
    "_generated/vars.html",
    "_generated/nav/*",
]
ogp_site_url = html_baseurl
ogp_site_name = project
ogp_image = html_baseurl + "_static/images/earthsciencekit_logo.png"
ogp_social_cards = {"enable": False}

# Page-view counts with GoatCounter (no cookies, no personal data). One
# site, cpoli.goatcounter.com, covers every cpoli.github.io project; the
# URL path tells the kits apart.
html_js_files = [
    (
        "https://gc.zgo.at/count.js",
        {"async": "async", "data-goatcounter": "https://cpoli.goatcounter.com/count"},
    ),
]
html_logo = "_static/images/earthsciencekit_logo_transparent.png"
html_theme_options = {
    "github_url": "https://github.com/cpoli/earthsciencekit",
    "icon_links": [
        {
            "name": "PyPI",
            "url": "https://pypi.org/project/earthsciencekit/",
            "icon": "fa-brands fa-python",
            "type": "fontawesome",
        },
        {
            "name": "Charles Poli",
            "url": "https://cpoli.github.io/",
            "icon": "fa-solid fa-user",
            "type": "fontawesome",
        },
    ],
    "navbar_end": ["theme-switcher", "navbar-icon-links"],
    "show_toc_level": 2,
    "navigation_with_keys": True,
    "navigation_depth": 2,
    "logo": {
        "alt_text": "earthsciencekit logo",
    },
}
exclude_patterns = [
    "_build",
    "build",
    "jupyterlite_contents",
    "_contents",
    "_generated/nav/*",
    "_generated/grid_*.rst",
    "_generated/vars.rst",
]
# The Smithsonian Global Volcanism Program answers automated requests with 403.
# The JupyterLite site under lite/ only exists in the html build.
linkcheck_ignore = [r"https://volcano\.si\.edu/", r"(\.\./)*lite/"]

SUBPACKAGES = [
    {
        "name": "plate_tectonics",
        "category": "Solid Earth",
        "blurb": "Euler plate motion, spreading, subduction, isostasy, flexure and lithosphere cooling.",
    },
    {
        "name": "seismology",
        "category": "Solid Earth",
        "blurb": "Elastic wave speeds, reflection, seismic moment, source pulses and damped response.",
    },
    {
        "name": "atmosphere",
        "category": "Fluid Earth and Climate",
        "blurb": "Hydrostatic balance, dry thermodynamics, moisture, rotation and parcel ascent.",
    },
    {
        "name": "climate",
        "category": "Fluid Earth and Climate",
        "blurb": "Radiative balance, forcing, heat storage, carbon baselines and climate adjustment.",
    },
    {
        "name": "oceanography",
        "category": "Fluid Earth and Climate",
        "blurb": "Tides, waves, seawater density, geostrophy, the Ekman spiral, wind-driven gyres and thermohaline boxes.",
    },
    {
        "name": "volcanology",
        "category": "Solid Earth",
        "blurb": (
            "Radiometric dating, isotope and trace-element geochemistry, magma viscosity and ascent, "
            "ground deformation and eruption columns."
        ),
    },
    {
        "name": "geophysics",
        "category": "Solid Earth",
        "blurb": "Gravity anomalies, the figure of the Earth, the geoid, the geomagnetic field, paleomagnetism and the dynamo.",
    },
    {
        "name": "hydrology",
        "category": "Fluid Earth and Climate",
        "blurb": (
            "Catchment water balance, Darcy and Dupuit groundwater flow, Theis wells, infiltration, "
            "open channels, unit hydrographs, flood routing and evaporation."
        ),
    },
    {
        "name": "glaciology",
        "category": "Fluid Earth and Climate",
        "blurb": (
            "Glen's flow law, plastic and shallow-ice profiles, sliding, crevasses, mass balance, "
            "sea-ice growth, postglacial rebound, ice-core dating, firn densification, degree-day melt "
            "and marine grounding lines."
        ),
    },
    {
        "name": "geomorphology",
        "category": "Solid Earth",
        "blurb": (
            "Settling, the Shields threshold, suspension and bedload, hillslope creep and scarps, stream power "
            "and river profiles, network scaling, blown sand and cosmogenic erosion rates."
        ),
    },
]


def _jupyterlite_install_cell(notebook_content, notebook_filename):
    """Prepend a ``%pip install`` cell so the Pyodide kernel fetches earthsciencekit from PyPI."""
    notebook_content["cells"].insert(
        0,
        {"cell_type": "code", "execution_count": None, "metadata": {}, "outputs": [], "source": ["%pip install earthsciencekit"]},
    )


sphinx_gallery_conf = {
    "examples_dirs": [f"../../examples/{s['name']}" for s in SUBPACKAGES],
    "gallery_dirs": [f"api/gallery/{s['name']}" for s in SUBPACKAGES],
    "filename_pattern": r"/plot_",
    "download_all_examples": True,
    "within_subsection_order": "FileNameSortKey",
    # Records what each example runs, so that only a change to it reruns the example.
    "reset_modules": ("matplotlib", "seaborn", "gallery_cache.trace"),
    "reset_modules_order": "both",
    "backreferences_dir": "gen_modules/backreferences",
    "doc_module": ("earthsciencekit",),
    "abort_on_example_error": True,
    "matplotlib_animations": (True, "jshtml"),
    # "Launch JupyterLite" button: runs the notebook in the browser on Pyodide,
    # which has NumPy, SciPy and Matplotlib, with no server.
    "jupyterlite": {"use_jupyter_lab": True, "notebook_modification_function": _jupyterlite_install_cell},
    # Run the examples in one worker process per core; EARTHSCIENCEKIT_GALLERY_JOBS=1
    # runs them one at a time in the Sphinx process instead.
    "parallel": int(os.environ.get("EARTHSCIENCEKIT_GALLERY_JOBS", os.cpu_count() or 1)),
}

# The quickstart notebook also ships in the JupyterLite site, so the landing
# page's JupyterLite link opens on it; sphinx-gallery appends its own notebooks
# to this list. Its first code cell installs earthsciencekit with %pip, which works on Pyodide.
jupyterlite_contents = ["../../notebooks/quickstart.ipynb"]


def _cards(entries):
    text = ".. grid:: 1 2 3 3\n   :gutter: 2\n\n"
    for title, target, description in entries:
        text += f"   .. grid-item-card:: {title}\n      :link: {target}\n      :link-type: doc\n\n      {description}\n\n"
    return text


def _generate_domain_docs(app):
    generated = Path(app.srcdir) / "_generated"

    def write(relative, text):
        target = generated / relative
        # An unchanged file keeps its modification time, or Sphinx rebuilds every page using it.
        if target.exists() and target.read_text(encoding="utf-8") == text:
            return
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")

    write("vars.rst", f".. |num_subpackages| replace:: {len(SUBPACKAGES)}\n")
    targets = {
        "hub": lambda n: f"/_generated/subpackages/{n}",
        "history": lambda n: f"/history/{n}_breakthroughs",
        "examples": lambda n: f"/api/gallery/{n}/index",
        "api": lambda n: f"/api/{n}",
    }
    categories = list(dict.fromkeys(s["category"] for s in SUBPACKAGES))
    for kind, target in targets.items():
        chunks = []
        for category in categories:
            chunks.append(f".. rubric:: {category}\n\n")
            chunks.append(
                _cards([(f"earthsciencekit.{s['name']}", target(s["name"]), s["blurb"]) for s in SUBPACKAGES if s["category"] == category])
            )
        write(f"grid_{kind}.rst", "\n".join(chunks))
    for domain in SUBPACKAGES:
        name = domain["name"]
        title = f"earthsciencekit.{name}"
        entries = [
            ("History", targets["history"](name), "Foundational ideas linked to the implementation."),
            ("Examples", targets["examples"](name), "Executed scripts, plots, source and notebook downloads."),
            ("API reference", targets["api"](name), "Public classes, functions and result objects."),
        ]
        write(
            f"subpackages/{name}.rst",
            f"{title}\n{'=' * len(title)}\n\n{domain['blurb']}\n\n"
            + _cards(entries)
            + f"\n:doc:`Units, assumptions and numerical validation </guides/{name}>`.\n",
        )
        nav = [
            f":doc:`Domain hub <{targets['hub'](name)}>`",
            f":doc:`History <{targets['history'](name)}>`",
            f":doc:`Examples <{targets['examples'](name)}>`",
            f":doc:`API reference <{targets['api'](name)}>`",
        ]
        write(f"nav/{name}.rst", ".. container:: subpkg-nav\n\n   " + " · ".join(nav) + "\n")


def _homepage_at_site_root(app, pagename, templatename, context, doctree):
    """Give the homepage the site root, not /index.html, as its one address.

    External links point at the root. With index.html as the canonical URL,
    search engines treat the root as an alternate page and don't index it.
    """
    if pagename != app.config.root_doc or app.builder.name != "html":
        return
    root = app.config.html_baseurl
    context["pageurl"] = root
    context["metatags"] = context.get("metatags", "").replace(f'content="{root}index.html"', f'content="{root}"')
    app.sitemap_links.put(("", None))


def setup(app):
    app.connect("builder-inited", _generate_domain_docs)
    # Before sphinx-gallery (priority 500) decides which examples to skip.
    app.connect("builder-inited", gallery_cache.refresh, priority=100)
    app.connect("build-finished", gallery_cache.save_mtimes)
    # After the theme and sphinxext-opengraph have set their own URLs.
    app.connect("html-page-context", _homepage_at_site_root, priority=900)
