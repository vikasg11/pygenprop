"""Checks that CLI registration and browser assignment avoid optional imports."""

import subprocess
import sys
import unittest
from pathlib import Path


class BrowserCoreImportTests(unittest.TestCase):
    def test_flatfile_assignment_runs_without_importing_pandas(self):
        repository_root = Path(__file__).resolve().parents[2]
        script = r'''
import sys
from io import StringIO
from pygenprop.cli import build_parser
from pygenprop.assignment_file_parser import parse_interproscan_file
from pygenprop.assign import AssignmentCache
from pygenprop.evidence import Evidence
from pygenprop.functional_element import FunctionalElement
from pygenprop.genome_property import GenomeProperty
from pygenprop.step import Step
from pygenprop.tree import GenomePropertiesTree

build_parser()
help_text = build_parser().format_help()
assert all(command in help_text for command in (
    "assign", "export", "list", "show", "search", "build", "merge", "info", "preprocess"
))
assert "sqlalchemy" not in sys.modules
assert "pandas" not in sys.modules
evidence = Evidence(evidence_identifiers=["IPR000001"], sufficient=True)
element = FunctionalElement("TEST", "test function", evidence=[evidence], required=True)
step = Step(1, functional_elements=[element])
prop = GenomeProperty("GenProp0001", "test property", "METAPATH", steps=[step])
step.parent = prop
tree = GenomePropertiesTree(prop)
cache = parse_interproscan_file(StringIO("protein\tsequence\t100\tPfam\tIPR000001\n"))
cache.bootstrap_assignments(tree)
assert cache.get_property_assignment("GenProp0001") == "YES"
assert cache.get_step_assignment("GenProp0001", 1) == "YES"
assert "pandas" not in sys.modules
'''
        subprocess.run(
            [sys.executable, "-c", script],
            check=True,
            cwd=str(repository_root),
        )


if __name__ == "__main__":
    unittest.main()
