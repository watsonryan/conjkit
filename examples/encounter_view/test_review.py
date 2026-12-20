## @file test_review.py
# @brief Verify the operator review queue, revision plots and offline data boundaries.
# @author Watson
from contextlib import redirect_stderr
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import review


## @brief Keep ground study assumptions explicit across both report formats.
class Review(unittest.TestCase):
    ## @brief Reject obsolete input options before reading messages or writing reports.
    def test_inputs(self):
        for key in ("--maneuver", "--plan", "--lead-s", "--dv-mps"):
            with self.subTest(option=key), redirect_stderr(io.StringIO()) as error:
                with self.assertRaises(SystemExit) as exit_status:
                    review.main(["--history", "unused", "--driver", "unused", "--out", "unused", key, "x"])
                self.assertEqual(exit_status.exception.code, 2)
                self.assertIn("unrecognized arguments", error.getvalue())

    ## @brief An event label must remain inert in the single-file offline report.
    def test_script_embedding(self):
        bad = "</script><script>alert('unsafe')</script>"
        html = review.dashboard(dict(fleet=dict(events=[], label=bad)), [])
        for token in (bad, "/*CONJKIT_REVIEW*/", "/*CONJKIT_PLOTS*/", "innerHTML", "https://", "fetch("):
            with self.subTest(token=token):
                self.assertNotIn(token, html)

    ## @brief Exercise the actual browser controls on the synthetic integration report.
    # @param dest Fresh, private directory holding the generated HTML.
    # @param chrome Path to a trusted Chromium-compatible executable.
    def check_browser(self, dest, chrome):
        html = (dest / "review.html").read_text(encoding="utf-8")
        probe = r"""
        <script>
        /// @brief Assert UI behavior after document load and leave a machine-readable result.
        window.addEventListener("load", () => {
          const check = (condition, message) => { if(!condition) throw new Error(message); };
          const buttons = [...document.querySelectorAll("#queue button")];
          check(buttons.length===5 && el("fig").naturalWidth>0, "fleet and chart");
          let receipts=0;
          for(const [i,button] of buttons.entries()){
            button.click();
            check(el("current").textContent.includes(fleet.events[i].latest.message_id), "message");
            check(el("fig").getAttribute("src")===plots[i], "switched figure");
            receipts+=el("receipts").rows.length;
            for(const [k,b] of [...el("receipts").querySelectorAll("button")].entries()){
              b.click();
              const rev=[...fleet.events[i].revisions].reverse()[k];
              check(el("motion").open && el("track").srcdoc===motion[rev.sha256], "3D source");
              el("dismiss").click();
            }
          }
          check(receipts===16, "receipts");
          buttons[0].click();
          check(el("validity").textContent.includes("2024-02-28 17:15:00 UTC"), "age limit");
          check(el("metrics").textContent.includes("100.00 m"), "metric units");
          check(el("milestones").textContent.includes("2024-02-28 20:00:00"), "review deadline");
          check(el("milestones").textContent.includes("2024-02-29 00:00:00"), "TCA");
          check(el("validity").textContent.includes("Refresh by review"), "refresh");
          document.body.textContent="Conjkit controls passed";
        });
        </script>"""
        test = dest / "probe.html"
        test.write_text(html.replace("</body>", probe+"</body>"), encoding="utf-8")
        run = subprocess.run([chrome, "--headless", "--disable-background-networking", "--no-first-run",
                              "--disable-extensions", "--disable-sync", "--disable-gpu",
                              "--user-data-dir="+str(dest/"profile"), "--dump-dom", test.as_uri()],
                             capture_output=True, timeout=60, check=True)
        self.assertIn(b"<body>Conjkit controls passed</body>", run.stdout,
                      run.stderr.decode(errors="replace")[-1000:])

    ## @brief Match all plotted receipts to original bytes and the focused event to its revision plate.
    @unittest.skipUnless(os.getenv("CONJKIT_VIEW"), "build the encounter_view example")
    def test_bundle(self):
        demo = Path(__file__).resolve().parent / "demo"
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp) / "report"
            args = ["--driver", os.environ["CONJKIT_VIEW"], "--history", str(demo / "history.json"),
                    "--event", "TEST-1A", "--out", str(dest)]
            self.assertEqual(review.main(args), 0)
            data = json.loads((dest / "review.json").read_bytes())
            self.assertEqual(set(data), {"fleet"})
            fleet = data["fleet"]
            self.assertEqual(len(list(dest.glob("*-history.png"))), len(fleet["events"]))
            self.assertEqual(len(list(dest.glob("*-fleet.png"))), 1)
            self.assertTrue((dest / "review.pdf").read_bytes().startswith(b"%PDF"))
            self.assertTrue((dest / "revisions.pdf").read_bytes().startswith(b"%PDF"))
            self.assertIn("TEST-1", (dest / "revisions.txt").read_text())
            self.assertTrue((dest / "revisions.png").is_file())
            self.assertTrue((dest / "revisions.csv").is_file())
            html = (dest / "review.html").read_text()
            self.assertIn("data:image/", html)
            payload = json.loads(html.partition("const {fleet, plots, motion} = ")[2].partition(";\n")[0])
            self.assertEqual(payload["fleet"], fleet)
            self.assertEqual(len(payload["plots"]), len(fleet["events"]))
            self.assertEqual(set(payload["motion"]), {r["sha256"] for e in fleet["events"]
                                                      for r in e["revisions"]})
            self.assertEqual(len(payload["motion"]), 16)
            if os.environ.get("CONJKIT_BROWSER"):
                self.check_browser(dest, os.environ["CONJKIT_BROWSER"])
            with self.assertRaisesRegex(ValueError, "new output"):
                review.export(data, dest)
