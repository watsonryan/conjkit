## @file doc_links.py
# @brief Check the Markdown link checker on a synthetic tree and on this repository.
# @author Watson
"""Broken paths and anchors must be reported. Code, external links and valid anchors must not."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import doc_links


## @brief Exercise each link form once, then require a clean repository.
class DocLinks(unittest.TestCase):
    ## @brief Write Markdown files into a new directory and list their broken links.
    # @param files Text of each file keyed by its relative path.
    # @return One line per broken link, without the directory prefix.
    def broken(self, files):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name, text in files.items():
                (root / name).parent.mkdir(parents=True, exist_ok=True)
                (root / name).write_text(text, encoding="utf-8")
            return doc_links.broken(root, [root / name for name in files])

    ## @brief Existing files and headings resolve, including repeated and punctuated headings.
    def test_valid_links_pass(self):
        self.assertEqual(self.broken({
            "a.md": "[b](sub/b.md) [top](sub/b.md#r13--evidence-by-case) [again](sub/b.md#use-1)\n"
                    "[here](#local-title) [web](https://example.invalid/x.md#none)\n# Local `title`\n",
            "sub/b.md": "# R13 · Evidence by case\n## Use\n## Use\n[up](../a.md#local-title)\n",
        }), [])

    ## @brief A missing file and a missing heading are each reported with their line.
    def test_missing_targets_are_reported(self):
        found = self.broken({"a.md": "text\n[gone](missing.md)\n[bad](b.md#absent)\n",
                             "b.md": "# Present\n"})
        self.assertEqual(found, ["a.md:2: missing.md does not exist",
                                 "a.md:3: b.md has no heading #absent"])

    ## @brief Link syntax inside code spans and fenced blocks is not a link.
    def test_code_is_ignored(self):
        self.assertEqual(self.broken({
            "a.md": "Run `ctest -R '^x[.](a\\|b)$'` and `[x](nowhere.md)`.\n"
                    "```sh\necho '[y](nowhere.md)'\n```\n"}), [])

    ## @brief A heading inside a fenced block is not an anchor.
    def test_fenced_heading_is_not_an_anchor(self):
        found = self.broken({"a.md": "[x](#build)\n```sh\n# build\n```\n"})
        self.assertEqual(found, ["a.md:1: a.md has no heading #build"])

    ## @brief Every relative link in the tracked guides resolves.
    def test_repository_links_resolve(self):
        root = Path(__file__).resolve().parents[1]
        self.assertEqual(doc_links.broken(root), [])


if __name__ == "__main__":
    unittest.main()
