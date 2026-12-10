#!/usr/bin/env python3
"""Build a static Sphinx site from the public files in docs/docgen.toml."""

import argparse
import posixpath
import re
import shutil
import subprocess
import tempfile
import tomllib
from pathlib import Path
from urllib.parse import quote, urlsplit

from docutils import nodes
from markdown_it import MarkdownIt
from sphinx import addnodes
from sphinx.application import Sphinx
from sphinx.transforms.post_transforms import SphinxPostTransform


ROOT = Path(__file__).resolve().parents[1]


def tracked_files():
    """Return repository-relative names from the Git index."""
    result = subprocess.run(
        ["git", "-C", str(ROOT), "ls-files", "-z"],
        check=True,
        capture_output=True,
        text=True,
    )
    return set(result.stdout.rstrip("\0").split("\0"))


def public_file(name, tracked):
    """Confirm a public file is tracked and resolve it without following links."""
    path = ROOT / name
    if name not in tracked or not path.is_file() or path.resolve() != path:
        raise ValueError(f"Public site entry must be a tracked regular file: {name}")
    return path


def add_navigation(text, entries, *, hidden=True):
    """Add the selected child pages to the site navigation."""
    if not entries:
        return text
    table = "\n".join(entries)
    options = ":hidden:" if hidden else ":maxdepth: 1"
    return f"{text.rstrip()}\n\n```{{toctree}}\n{options}\n\n{table}\n```\n"


def github_slug(text):
    """Match the anchor convention used by the source Markdown."""
    return re.sub(r"[^\w\- ]", "", text.strip().lower()).replace(" ", "-")


def stage_pages(source, config, tracked):
    """Copy the public pages and approved assets into an isolated source tree."""
    site = config["site"]
    pages = site["pages"]
    assets = site.get("assets", [])
    if not pages or len(set(pages + assets)) != len(pages + assets):
        raise ValueError("List each public page and asset once in docs/docgen.toml")
    if any(not page.endswith(".md") for page in pages) or "index.md" in pages:
        raise ValueError("List Markdown pages other than the generated index.md")

    reference = Path(config["reference"].get("out", "docs/reference"))
    api_index = (reference / "README.md").as_posix()
    api_pages = [
        page for page in pages if Path(page).parent == reference and page != api_index
    ]
    navigation = [
        "/" + page.removesuffix(".md") for page in pages if page not in api_pages
    ]
    (source / "index.md").write_text(
        add_navigation(f"# {site['title']}\n", navigation, hidden=False),
        encoding="utf-8",
    )
    parser = MarkdownIt()
    for name in pages:
        page = public_file(name, tracked)
        content = page.read_text(encoding="utf-8")
        for token in parser.parse(content):
            if token.type == "fence" and token.info.lstrip().startswith("{"):
                directive = token.info.lstrip().split("}", 1)[0].removeprefix("{")
                if directive not in {"math", "note", "tip", "warning"}:
                    raise ValueError(f"{name}: unsupported public directive {directive!r}")
        if Path(name).parent == reference:
            content = content.split("\n## Internal symbols\n", maxsplit=1)[0].rstrip() + "\n"
        if name == api_index:
            content = add_navigation(content, [Path(p).stem for p in api_pages])
        output = source / name
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(content, encoding="utf-8")
    for name in assets:
        asset = public_file(name, tracked)
        if asset.suffix.lower() not in {".gif", ".jpeg", ".jpg", ".pdf", ".png", ".svg", ".webp"}:
            raise ValueError(f"Unsupported public asset type: {name}")
        output = source / name
        output.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(asset, output)


def connect_repository_links(app, tracked, site):
    """Send links to unshipped repository paths to their GitHub location."""
    repository = site["repository"]
    branch = site["branch"]
    if not re.fullmatch(r"[\w.-]+/[\w.-]+", repository):
        raise ValueError("Set site.repository to the GitHub owner/repository")

    class RepositoryLinks(SphinxPostTransform):
        """Resolve links to tracked source files before MyST handles site links."""

        default_priority = 8

        def run(self, **kwargs):
            for node in list(self.document.findall(addnodes.pending_xref)):
                if node["reftype"] != "myst" or node.get("refdomain"):
                    continue
                target = urlsplit(node["reftarget"])
                if not target.path or target.scheme or target.netloc:
                    continue
                refdir = posixpath.dirname(node["refdoc"])
                if target.path.startswith("/"):
                    path = target.path.lstrip("/")
                else:
                    path = posixpath.join(refdir, target.path)
                path = posixpath.normpath(path)
                if path in tracked and not target.path.endswith("/"):
                    kind = "blob"
                elif any(name.startswith(path + "/") for name in tracked):
                    kind = "tree"
                else:
                    continue
                address = f"https://github.com/{repository}/{kind}/{quote(branch, safe='')}/{quote(path)}"
                if target.fragment:
                    address += "#" + quote(target.fragment)
                link = nodes.reference("", "", refuri=address)
                link.extend(child.deepcopy() for child in node[0].children)
                node.replace_self(link)

    app.add_post_transform(RepositoryLinks)


def validate_doctree(app, doctree):
    """Use only staged local assets and render Wolfram Language code."""
    source = Path(app.srcdir).resolve()
    for node in doctree.findall(nodes.image):
        # The Sphinx image collector normalizes this path relative to the source root.
        uri = urlsplit(node["uri"])
        path = (source / uri.path).resolve()
        if uri.scheme or uri.netloc or not path.is_relative_to(source) or not path.is_file():
            raise ValueError(f"List each site image as a public asset: {node['uri']}")
    for node in doctree.findall(addnodes.download_reference):
        target = node["reftarget"]
        _, asset = app.env.relfn2path(target)
        path = Path(asset).resolve()
        if not path.is_relative_to(source) or not path.is_file():
            raise ValueError(f"List each site download as a public asset: {target}")
    for node in doctree.findall(nodes.literal_block):
        if node.get("language") == "mathematica":
            node["force"] = True


def build(output):
    """Run a strict HTML build and copy only the rendered site."""
    with (ROOT / "docs/docgen.toml").open("rb") as file:
        config = tomllib.load(file)
    site = config["site"]
    tracked = tracked_files()
    with tempfile.TemporaryDirectory() as work:
        source = Path(work) / "source"
        source.mkdir()
        stage_pages(source, config, tracked)
        html = Path(work) / "html"
        app = Sphinx(
            srcdir=source,
            confdir=None,
            outdir=html,
            doctreedir=Path(work) / "doctrees",
            buildername="html",
            warningiserror=True,
            confoverrides={
                "project": site["title"],
                "extensions": ["myst_parser"],
                "myst_enable_extensions": ["amsmath", "dollarmath"],
                "myst_heading_anchors": 6,
                "myst_heading_slug_func": f"{__name__}.github_slug",
                "html_copy_source": False,
                "html_show_sourcelink": False,
                "html_sidebars": {"**": ["globaltoc.html", "localtoc.html", "searchbox.html"]},
            },
        )
        connect_repository_links(app, tracked, site)
        app.connect("doctree-read", validate_doctree)
        app.build()
        if app.statuscode:
            return app.statuscode
        shutil.copytree(html, output, dirs_exist_ok=True)
    return 0


def main():
    """Read the output directory from the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="empty path for the rendered site")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error(f"Output directory must be empty: {output}")
    try:
        return build(output)
    except ValueError as error:
        parser.error(str(error))


if __name__ == "__main__":
    raise SystemExit(main())
