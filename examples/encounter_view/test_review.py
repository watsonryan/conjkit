## @file test_review.py
# @brief Verify the operator report joins, scheduling, plots and offline data boundaries.
# @author Watson
from copy import deepcopy
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import review


## @brief Keep ground study assumptions explicit across both report formats.
class Review(unittest.TestCase):
    ## @brief Construct an event with exactly 30 minutes of review work before a latest burn.
    def setUp(self):
        message = dict(sha256="a"*64, message_id="M1", tca="2024-03-01T01:00:00Z",
                       radius_m=10.)
        ## @brief Visible event with one UTC offset and one execution allowance.
        self.fleet = dict(shared=False, tai_minus_utc=37, cut=1.e-4, synthetic=True, as_of="2024-02-29T23:00:00Z",
                          margins_s=dict(execution=1800), events=[
                              dict(id="A", primary="P", secondary="S", latest=message,
                                   expires="2024-03-01T00:05:00Z", latest_burn="2024-03-01T00:30:00Z")])
        ## @brief Five trial epochs bracketing timing boundaries.
        self.plan = dict(tai_minus_utc=37, cut=1.e-4, synthetic=True, event_id="A", primary="P", target="S",
                         sha256=message["sha256"], message_id="M1", epoch_utc=message["tca"],
                         coast=dict(screens=[dict(radius_m=10.)]), candidates=[
                             dict(lead_s=s, new=[]) for s in [1799, 1800, 5399, 5400, 7201]])

    ## @brief Allow the supplied last burn but expire the review at equality across leap day.
    def test_margins(self):
        review.schedule(self.fleet, self.plan)
        rows = self.plan["candidates"]
        expected = ["After limit", "In window", "In window", "Review due", "Burn passed"]
        self.assertEqual(len(rows), len(expected))
        for row, timing in zip(rows, expected):
            with self.subTest(lead_s=row["lead_s"], expected=timing):
                self.assertEqual(row["timing"], timing)
        self.assertEqual(rows[1]["burn_utc"], "2024-03-01T00:30:00Z")
        self.assertEqual(rows[1]["review_utc"], "2024-03-01T00:00:00Z")
        self.assertEqual(rows[2]["slack_s"], 1)
        self.assertEqual(rows[3]["slack_s"], 0)

    ## @brief Reject stale revisions even if their labels and nominal epoch are unchanged.
    def test_mismatch(self):
        for field, value in dict(tai_minus_utc=32, synthetic=False, cut=.02, event_id="B", message_id="M2",
                                primary="Q", target="X", epoch_utc="2024-03-01T01:00:01Z",
                                sha256="b"*64).items():
            with self.subTest(field=field), self.assertRaises(ValueError):
                review.schedule(self.fleet, dict(self.plan, **{field: value}))
        with self.assertRaises(ValueError):
            review.schedule(dict(self.fleet, shared=True), self.plan)
        changed = deepcopy(self.plan)
        changed["coast"]["screens"][0]["radius_m"] = 11.
        with self.assertRaises(ValueError):
            review.schedule(self.fleet, changed)

    ## @brief A future plan may not open its pinned CDM or run a propagation.
    def test_future_plan(self):
        import maneuver
        path = Path(__file__).with_name("demo") / "plan.json"
        with patch("maneuver.sources", side_effect=AssertionError("opened future CDM")):
            with self.assertRaisesRegex(ValueError, "visible"):
                maneuver.load(path, "unused", visible={"TEST-1A": "a"*64})

    ## @brief A high non-target coast risk still earns a mark if it stays above threshold.
    def test_existing_risk(self):
        import sheets
        import view
        screen = dict(object="S", pc=1e-7, introduced=False, above=False, tca_s=0., miss_m=180.)
        other = dict(screen, object="Other", pc=.005, above=True)
        coast = dict(screens=[screen, other], target_pc=1e-7, worst_pc=.005)
        trial = dict(coast, timing="In window", lead_s=3600, dv_mps=.1, new=[])
        plan = dict(self.plan, coast=coast, candidates=[trial], window_s=[-1, 1])
        fig = sheets.trades(self.fleet, plan, [3600], [.1], 1)
        self.addCleanup(view.plt.close, fig)
        self.assertIn("•", [t.get_text() for t in fig.texts])

    ## @brief Distinguish adjacent burn times and impulses in the print matrix.
    def test_grid_labels(self):
        import sheets
        for values, is_lead in (([3600, 3600.1], True), ([.075001, .075002], False)):
            labels = sheets.axis_labels(values, is_lead)
            self.assertEqual(len(set(labels.values())), 2)
            self.assertEqual(set(labels), set(values))

    ## @brief An event label must remain inert in the single-file offline report.
    def test_script_embedding(self):
        bad = "</script><script>alert('unsafe')</script>"
        html = review.dashboard(dict(fleet=dict(events=[], label=bad), plan=None), [])
        for token in (bad, "/*CONJKIT_REVIEW*/", "/*CONJKIT_PLOTS*/", "innerHTML", "https://", "fetch("):
            with self.subTest(token=token):
                self.assertNotIn(token, html)

    ## @brief Keep the selected trial explicit and open the individual coast-to-trial comparison.
    def test_focused_report(self):
        html = review.dashboard({"fleet": {}, "plan": None}, [], trial=(14400, -0.075))
        self.assertIn("const initialTrial = [14400, -0.075]", html)
        self.assertIn('id="risk-plot"', html)
        self.assertIn('id="refresh-status"', html)
        self.assertNotIn("/*CONJKIT_TRIAL*/", html)

    ## @brief Publish the selected example with matching data, initial state and both vector sheets.
    @unittest.skipUnless(os.getenv("CONJKIT_VIEW") and os.getenv("CONJKIT_MANEUVER"),
                         "build both optional C++ examples")
    def test_publication(self):
        demo = Path(__file__).resolve().parent / "demo"
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp) / "report"
            args = ["--driver", os.environ["CONJKIT_VIEW"], "--history", str(demo / "history.json"),
                    "--maneuver", os.environ["CONJKIT_MANEUVER"], "--plan", str(demo / "plan.json"),
                    "--lead-s", "14400", "--dv-mps", "-0.075", "--out", str(dest)]
            self.assertEqual(review.main(args), 0)
            self.assertIn("const initialTrial = [14400.0, -0.075]", (dest/"review.html").read_text())
            for name in ("revisions", "history"):
                self.assertTrue((dest/(name+".pdf")).read_bytes().startswith(b"%PDF"))
                self.assertIn("TEST-1", (dest/(name+".txt")).read_text())
                self.assertTrue((dest/(name+".png")).is_file())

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
          el("burns").click();
          check(el("fleet").hidden && !el("trades").hidden, "maneuver tab");
          const matrix=document.querySelectorAll("#matrix button");
          check(matrix.length===60, "grid size");
          check(matrix[0].textContent.includes("9.84e-25"), "first target");
          el("worst").click();
          check(matrix[0].textContent.includes("3.792e-1"), "largest Pc");
          el("target").click();
          let added=0, due=0, below=0;
          for(const button of matrix){
            button.click();
            const newRisk=el("change").textContent.includes("New crossing");
            check(el("screens").rows.length===3, "secondary count");
            check(newRisk===button.classList.contains("new"), "new crossing");
            const traces=el("risk-plot").querySelectorAll(".risk-row");
            check(traces.length===3, "all probability traces");
            for(const [i,tr] of [...traces].entries()){
              const trial=plan.candidates.find(c=>cells.some(([b,t])=>b===button && c===t));
              check(Number(tr.dataset.coast)===plan.coast.screens[i].pc, "coast marker");
              check(Number(tr.dataset.trial)===trial.screens[i].pc, "trial marker");
              check(tr.classList.contains("introduced")===trial.screens[i].introduced, "transfer state");
              check(el("refresh-status").textContent.includes(trial.refresh_by_burn?"Refresh":"Current"),
                    "independent source clock");
            }
            if(newRisk) added++;
            if(el("timing").textContent!=="In window") due++;
            else if(!document.querySelector("#screens tr.warn")) below++;
          }
          check(added===23 && due===10 && below===8, "screen and timing counts");
          check(el("summary").textContent.includes("4 need a refresh by review and 8 by burn"), "forecast");
          check(el("burn-times").textContent.includes("Refresh by burn"), "burn validity");
          el("events").click();
          check(el("trades").hidden && !el("fleet").hidden, "return to fleet");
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

    ## @brief Match every plotted scenario to its catalog, review status and source bytes.
    @unittest.skipUnless(os.getenv("CONJKIT_VIEW") and os.getenv("CONJKIT_MANEUVER"),
                         "build both optional C++ examples")
    def test_bundle(self):
        demo = Path(__file__).resolve().parent / "demo"
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp) / "report"
            args = ["--driver", os.environ["CONJKIT_VIEW"], "--history", str(demo / "history.json"),
                    "--maneuver", os.environ["CONJKIT_MANEUVER"], "--plan", str(demo / "plan.json"),
                    "--out", str(dest)]
            self.assertEqual(review.main(args), 0)
            data = json.loads((dest / "review.json").read_bytes())
            fleet, plan = data["fleet"], data["plan"]
            paired = next(e for e in fleet["events"] if e["id"] == plan["event_id"])
            self.assertEqual(paired["latest"]["sha256"], plan["sha256"])
            count = len(plan["leads_s"])*len(plan["dv_mps"])
            self.assertEqual(len(plan["candidates"]), count)
            self.assertTrue(any(c["new"] for c in plan["candidates"]))
            self.assertTrue(any(c["timing"] != "In window" for c in plan["candidates"]))
            self.assertTrue(any(c["timing"] == "In window" for c in plan["candidates"]))
            self.assertGreaterEqual(len(list(dest.glob("*.png"))), 2 + len(fleet["events"]))
            self.assertTrue((dest / "review.pdf").read_bytes().startswith(b"%PDF"))
            html = (dest / "review.html").read_text()
            self.assertIn("data:image/", html)
            payload = json.loads(html.partition("const {fleet, plan, plots, motion} = ")[2].partition(";\n")[0])
            self.assertEqual(set(payload["motion"]), {r["sha256"] for e in fleet["events"]
                                                      for r in e["revisions"]})
            self.assertEqual(len(payload["motion"]), 16)
            self.assertIn(plan["sha256"], html)
            if os.environ.get("CONJKIT_BROWSER"):
                self.check_browser(dest, os.environ["CONJKIT_BROWSER"])
            with self.assertRaisesRegex(ValueError, "new output"):
                review.export(data, dest)
