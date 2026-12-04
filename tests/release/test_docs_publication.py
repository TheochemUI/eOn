"""Exercise the Pages publisher against an isolated repository."""

import os
from pathlib import Path
import subprocess
import tempfile
import unittest


PUBLISHER = Path(__file__).resolve().parents[2] / "scripts/ci/publish_docs.sh"


class TestDocsPublication(unittest.TestCase):
    def test_root_updates_retain_tagged_guides_and_schema(self):
        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            origin = root / "origin.git"
            source = root / "source"
            html = root / "html"
            source.mkdir()
            html.mkdir()
            env = {
                **os.environ,
                "GIT_CONFIG_GLOBAL": os.devnull,
                "GIT_CONFIG_NOSYSTEM": "1",
                "GIT_AUTHOR_NAME": "Maintainer",
                "GIT_AUTHOR_EMAIL": "maintainer@example.org",
                "GIT_COMMITTER_NAME": "Maintainer",
                "GIT_COMMITTER_EMAIL": "maintainer@example.org",
            }

            def invoke(*args, check=True):
                return subprocess.run(
                    args, cwd=source, env=env, capture_output=True, text=True, check=check
                )

            def published(spec):
                return invoke("git", "--git-dir", origin, "show", f"gh-pages:{spec}").stdout

            def deploy(ref, check=True):
                return invoke(PUBLISHER, html, ref, check=check)

            invoke("git", "init", "--bare", origin)
            invoke("git", "init")
            invoke("git", "remote", "add", "origin", origin)
            invoke("git", "commit", "--allow-empty", "-m", "Release source")
            release = invoke("git", "rev-parse", "HEAD").stdout.strip()
            guide = Path("user_guide/lineb.html")
            schema = Path("schema/lineb.json")
            for name in [Path("index.html"), guide, schema, Path("_static/style.css")]:
                (html / name).parent.mkdir(exist_ok=True)
                (html / name).write_text(f"release {name}")
            (html / "CNAME").write_text("eondocs.org")
            (html / "obsolete.html").touch()
            deploy("refs/heads/main")
            dashboard = root / "dashboard"
            invoke("git", "clone", "--branch", "gh-pages", origin, dashboard)
            (dashboard / "bench").mkdir()
            (dashboard / "bench/index.json").write_text('{"benchmarks": []}')
            invoke("git", "-C", dashboard, "add", "bench")
            invoke("git", "-C", dashboard, "commit", "-m", "Publish dashboard")
            invoke("git", "-C", dashboard, "push", "origin", "gh-pages")
            dashboard_tree = invoke("git", "--git-dir", origin, "rev-parse", "gh-pages:bench").stdout
            deploy("refs/tags/v3.7.0")
            archived = invoke("git", "--git-dir", origin, "rev-parse", "gh-pages:versions/v3.7.0").stdout
            (html / guide).write_text("development guide")
            (html / "obsolete.html").unlink()
            (html / "CNAME").unlink()
            deploy("refs/tags/v3.7.0")
            invoke("git", "commit", "--allow-empty", "-m", "Development source")
            deploy("refs/heads/develop")
            deploy("refs/tags/v3.8.0")
            self.assertEqual(dashboard_tree, invoke("git", "--git-dir", origin, "rev-parse", "gh-pages:bench").stdout)
            self.assertNotEqual(deploy("refs/tags/v3.7.0", check=False).returncode, 0)
            self.assertEqual(published(guide), "development guide")
            self.assertEqual(published("CNAME"), "eondocs.org")
            self.assertEqual(published(".nojekyll"), "")
            self.assertEqual(published("versions/v3.7.0/.source-revision").strip(), release)
            self.assertEqual(published(f"versions/v3.7.0/{guide}"), f"release {guide}")
            self.assertEqual(published(f"versions/v3.7.0/{schema}"), f"release {schema}")
            self.assertEqual(published(f"versions/v3.8.0/{guide}"), "development guide")
            self.assertEqual(archived, invoke("git", "--git-dir", origin, "rev-parse", "gh-pages:versions/v3.7.0").stdout)
            stale = invoke("git", "--git-dir", origin, "cat-file", "-e", "gh-pages:obsolete.html", check=False)
            self.assertNotEqual(stale.returncode, 0)
            (html / "bench").mkdir()
            self.assertNotEqual(deploy("refs/tags/v3.9.0", check=False).returncode, 0)
