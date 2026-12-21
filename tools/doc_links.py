#!/usr/bin/env python3
## @file doc_links.py
# @brief Check that every relative link and heading anchor in the Markdown guides resolves.
# @author Watson
"""List relative Markdown links whose file or heading does not exist.

External links, code spans and fenced blocks are skipped. Heading anchors follow the rule
used when the guides are rendered: lowercase, punctuation removed, spaces as hyphens, and a
numeric suffix on a repeated heading.
"""

from pathlib import Path
import re
import subprocess
import sys

## @brief A Markdown link or image target, up to the first space or closing parenthesis.
LINK = re.compile(r"\]\(([^)\s]+)")
## @brief An inline code span, which can hold text that only looks like a link.
CODE = re.compile(r"`[^`]*`")


## @brief Yield the lines of one file that are outside fenced code blocks.
# @param path Markdown file.
# @return Pairs of one-based line number and text.
def prose(path):
    fenced = False
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if line.lstrip().startswith("```"):
            fenced = not fenced
        elif not fenced:
            yield number, line


## @brief Collect the anchors that the headings of one file produce.
# @param path Markdown file.
# @return Anchor names without the leading number sign.
def anchors(path):
    found, repeats = set(), {}
    for _, line in prose(path):
        heading = re.match(r"#{1,6}\s+(.*?)\s*$", line)
        if not heading:
            continue
        text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", heading.group(1))
        slug = "".join(c for c in text.lower() if c.isalnum() or c in " -_").replace(" ", "-")
        count = repeats.get(slug, 0)
        repeats[slug] = count + 1
        found.add(slug if count == 0 else f"{slug}-{count}")
    return found


## @brief List the Markdown files Git tracks or would track under one directory.
# @param root Repository root.
# @return Paths in a stable order, or every Markdown file when Git is unavailable.
def guides(root):
    listing = subprocess.run(["git", "-C", str(root), "ls-files", "-co", "--exclude-standard",
                              "*.md"], capture_output=True, text=True, check=False)
    if listing.returncode:
        return sorted(root.rglob("*.md"))
    return sorted(root / name for name in listing.stdout.splitlines())


## @brief Find every relative link whose target file or heading is missing.
# @param root Directory that reported paths are relative to.
# @param files Markdown files to check, or None for the guides under root.
# @return One line per broken link, as file, line and reason.
def broken(root, files=None):
    root = Path(root)
    found = []
    for path in guides(root) if files is None else files:
        for number, line in prose(path):
            for target in LINK.findall(CODE.sub("", line)):
                if re.match(r"[a-zA-Z][a-zA-Z0-9+.-]*:", target):
                    continue
                name, _, anchor = target.partition("#")
                goal = (path.parent / name) if name else path
                where = f"{path.relative_to(root).as_posix()}:{number}"
                if not goal.exists():
                    found.append(f"{where}: {name} does not exist")
                elif anchor and goal.suffix == ".md" and anchor not in anchors(goal):
                    found.append(f"{where}: {name or path.name} has no heading #{anchor}")
    return found


## @brief Check the guides of this repository from the command line.
# @return Zero when every relative link resolves, one otherwise.
def main():
    found = broken(Path(__file__).resolve().parents[1])
    for line in found:
        print(line)
    print(f"{len(found)} broken links" if found else "All relative links resolve")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
