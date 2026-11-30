import importlib
import importlib.metadata
import unittest
from unittest import mock

import HiCOLA


class VersionTests(unittest.TestCase):
    def tearDown(self):
        # Restore the module state from the real installed metadata.
        importlib.reload(HiCOLA)

    def test_version_from_installed_metadata(self):
        with mock.patch.object(importlib.metadata, "version", return_value="2.0.1.dev3") as version:
            importlib.reload(HiCOLA)
        version.assert_called_once_with("hicola-frontend")
        self.assertEqual(HiCOLA.__version__, "2.0.1.dev3")

    def test_version_fallback_without_metadata(self):
        missing = importlib.metadata.PackageNotFoundError("hicola-frontend")
        with mock.patch.object(importlib.metadata, "version", side_effect=missing):
            importlib.reload(HiCOLA)
        self.assertEqual(HiCOLA.__version__, "0.0.0")


if __name__ == "__main__":
    unittest.main()
