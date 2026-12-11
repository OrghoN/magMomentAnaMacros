#!/usr/bin/env python3
"""Unattended Stage 3b drain driver (docs/v2_design.md §4, route step 4; how to start it:
docs/next_steps.md). YOU run it, in your own shell on the AL9 host, after `source setup_nova.sh`,
with nohup (not tmux: the NOvA docs warn that tmux on the GPVMs is unreliable), and keep your
Kerberos ticket alive (jobsub's vault token is in ~). It refuses to act from inside the Claude
sandbox. The bearer token expires roughly hourly (NOvA docs, authentication.md), so the driver
renews it itself, non-interactively (`htgettoken ... --nooidc`, from your vault token), every
TOKEN_MIN minutes and before each jobsub call that follows; if that fails (vault token expired:
browser login needed), jobsub fails and the driver stops and mails as usual.
  nohup python -I scripts/drain_driver.py run --mail ADDR >> STATE_DIR/nohup.out 2>&1 &

Every POLL minutes it:
  1. reads the queue (jobsub_q, our jobs only). A failed query is never taken as an empty queue;
  2. removes, in the Stage 3b clusters and the drain clusters only:
       - held jobs (an auto-release reruns the job, which then fails with exit 17: entry 36);
       - running jobs with NumHolds > 0 (released ones, the same);
       - jobs running longer than HUNG_H hours (hung: entry 38, 0.7 MB for 13 h);
     the removed jobs reappear in the next drain list;
  3. for each sample of the current stage (and any undeferred sample of an earlier stage) whose
     jobs have all left the queue: inventory (step6_collect.py --no-parquet), which classifies each
     failed job from its log (nummfit.ntuple.FAIL_SIGNATURES), then
       - jobs whose SAM file lookup returned nothing ("sam_nofiles") are transient: drained again,
         and left out of the round's success fraction (log entry 46);
       - this round's success among the other drained jobs < MIN_ROUND_OK -> STOP, with the
         failure classes counted, for a human to read the logs (no more drains blindly);
       - nothing left to drain, or MAX_ROUNDS rounds done with no SAM failure left,
         or MAX_TOTAL_ROUNDS rounds done                                  -> the sample is done;
       - otherwise                                                        -> drain the rest;
     Samples without a CVMFS dataset cache list ask SAM live from every job; at most STAGGER of
     them are submitted per cycle, so ~2 000 live lookups do not start at once (entry 46). Samples
     are visited fewest rounds first (stage order among equals), so the re-drains of the first
     samples do not hold the slots while later samples wait for their round 2 (entry 53);
     Deferred samples (state "defer"; e.g. input on tape, waiting for a prestage) are skipped;
  4. when every non-deferred sample of the stage is done: all >= GOOD_FRAC good -> next stage
     (the mail names the deferred ones); otherwise STOP.

State, log and a status page: STATE_DIR (state.json, driver.log, status.md); Claude reads status.md.
Restartable: the state is saved after every action. A submission without a recorded cluster (the
driver died in between) stops it for a human look rather than risking a double drain.

  python -I scripts/drain_driver.py adopt LOG [LOG ...]   # start state from drains already submitted
  python -I scripts/drain_driver.py run [--once] [--dry] [--mail ADDR] [--poll MIN]
  python -I scripts/drain_driver.py status                 # read-only
  python -I scripts/drain_driver.py defer SAMPLE [...]     # skip a sample until undeferred
  python -I scripts/drain_driver.py undefer SAMPLE [...]   # take it up again (its last round is not judged)
  python -I scripts/drain_driver.py resume                 # clear a stop (then start `run` again)
"""
import argparse
import datetime as dt
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PYROOT = os.path.dirname(HERE)
sys.path.insert(0, PYROOT)
from nummfit import ntuple as nt  # noqa: E402

USER = os.environ.get("USER", "oneogi")
STATE_DIR = f"/exp/nova/data/users/{USER}/nummfit/drain_driver"
SNAPF = f"/exp/nova/data/users/{USER}/nummfit/grid_logs/SNAPSHOTS.txt"
SUBMIT = os.path.join(os.path.dirname(PYROOT), "nummfit_testrel", "scripts", "submit_ntuples_mc.sh")
PYTHON = sys.executable

STAGES = [
    ("a", ["overlay_calibup", "overlay_calibdown", "overlay_ckvup", "overlay_ckvdown",
           "overlay_lightlevelup", "overlay_lightleveldown"]),
    ("b", ["mec_nominal", "mec_calibup", "mec_calibdown", "mec_ckvup", "mec_ckvdown", "mec_llup",
           "mec_lldown", "mec_calibshape", "mec_aging"]),
    ("c", ["nd_nominal"]),
    ("d", ["nd_calibup", "nd_calibdown", "nd_calibshape", "nd_ckvup"]),
    ("e", ["nd_ckvdown", "nd_lightlevelup", "nd_lightleveldown", "nd_detectorageing"]),
]
GOOD_FRAC = 0.95       # a stage passes when every sample has >= 95 % good jobs
MIN_ROUND_OK = 0.80    # a drain round with fewer good is an infrastructure problem: stop
MAX_ROUNDS = 3         # drain rounds per sample (round 1 included)
MAX_TOTAL_ROUNDS = 6   # extra rounds only for SAM-lookup failures, up to this many in all
STAGGER = 2            # submissions per cycle of samples without a CVMFS cache list (live SAM lookups); 1 until entry 53
CACHE_DIR = "/cvmfs/nova.osgstorage.org/analysis/sam-cache"   # CAFANA_DATASET_CACHE_DIR (log entry 27)
HUNG_H = 6.0           # jobs take 0.5-2 h; the expected lifetime is 3 h
MAX_QFAIL = 4          # consecutive failed queue queries (one per cycle) before stopping
TOKEN_MIN = 30         # renew the bearer token when the last renewal is older than this (minutes)
HTGETTOKEN = ["htgettoken", "-a", "htvaultprod.fnal.gov", "-i", "nova", "--nooidc"]   # NOvA docs


def token_due(last_ok, t_now, minutes=TOKEN_MIN):
    """Renew when never renewed (last_ok None) or the last good renewal is older than `minutes`."""
    return last_ok is None or t_now - last_ok >= minutes * 60


def now():
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# ---------------------------------------------------------------- pure decisions (tests/test_drain_driver.py)
def decide_sample(sd, inv):
    """After a sample's jobs left the queue and a fresh inventory `inv` (njobs, good, drain list,
    optional fail: {job: class}): returns (action, info): ('stop', reason) | ('done', None) | ('submit', jobs).
    SAM-lookup failures ('sam_nofiles') are transient: they do not count against the round and get
    extra rounds, up to MAX_TOTAL_ROUNDS."""
    drain = sorted(int(k) for k in inv["drain"])
    fail = {int(k): v for k, v in (inv.get("fail") or {}).items()}
    sam = {k for k in drain if fail.get(k) == "sam_nofiles"}
    last = sd["rounds"][-1] if sd["rounds"] else None
    if last is not None and not last.get("waived"):
        tried = set(last["jobs"])
        failed = tried & set(drain)
        judged = tried - (failed & sam)                 # jobs that got their file list
        other = failed - sam
        ok = 1 - len(other) / len(judged) if judged else 1.0
        classes = {}
        for k in failed:
            c = fail.get(k) or "other"
            classes[c] = classes.get(c, 0) + 1
        last["result"] = {"ok_frac": ok, "failed": sorted(failed), "sam": len(failed & sam), "classes": classes,
                          "good": inv["good"], "at": now()}
        if ok < MIN_ROUND_OK:
            cls = ", ".join(f"{c} {n}" for c, n in sorted(classes.items()))
            return "stop", (f"round {len(sd['rounds'])}: only {100 * ok:.0f} % of the {len(judged)} drained jobs that "
                            f"got their file list are good (< {100 * MIN_ROUND_OK:.0f} %); failures by class: {cls}. "
                            "Read the failed jobs' logs (summary.md of the sample) before draining again "
                            "(offline = input on tape: defer the sample and ask for a prestage)")
    n = len(sd["rounds"])
    if not drain or n >= MAX_TOTAL_ROUNDS:
        return "done", None
    if n >= MAX_ROUNDS:
        return ("submit", sorted(sam)) if sam else ("done", None)
    return "submit", drain


def has_cache_list(defn, cache_dir=CACHE_DIR):
    """True when CAFAna on the worker reads the file list from CVMFS rather than asking SAM.
    An unreadable CVMFS path counts as no list (the cautious answer: stagger)."""
    try:
        return bool(defn) and os.path.isfile(os.path.join(cache_dir, f"{defn}.list"))
    except OSError:
        return False


def active_samples(stage, samples_state, defer):
    """Samples the cycle looks at: the current stage's, then earlier stages' not done and not deferred
    (an undeferred sample whose stage already passed)."""
    cur = [s for s in STAGES[stage][1] if s not in defer] if stage < len(STAGES) else []
    late = [s for _, ss in STAGES[:stage] for s in ss
            if s not in defer and s in samples_state and not samples_state[s].get("done")]
    return cur, late


def decide_stage(samples, invs):
    """All (non-deferred) samples of a stage done: ('next', None) or ('stop', reason)."""
    bad = [f"{s} {invs[s]['good']}/{invs[s]['njobs']}" for s in samples
           if invs[s]["good"] < GOOD_FRAC * invs[s]["njobs"]]
    return ("stop", "below 95 % good: " + ", ".join(bad)) if bad else ("next", None)


def cleanup_targets(queue, managed, t_now):
    """Jobs to remove: held; running after a hold; running longer than HUNG_H. queue: list of dicts."""
    out = []
    for j in queue:
        if j["cluster"] not in managed:
            continue
        if j["status"] == 5:
            h = j.get("hold")
            out.append((j, "held" + (f" (HoldReasonCode {h[0]}, subcode {h[1]})" if h else "")))
        elif j["status"] == 2 and j["holds"] > 0:
            out.append((j, "released after a hold (would end with exit 17)"))
        elif j["status"] == 2 and j["start"] and t_now - j["start"] > HUNG_H * 3600:
            out.append((j, f"running {(t_now - j['start']) / 3600:.1f} h (hung)"))
    return out


def inventory_ok(rc, fresh_summary):
    """step6_collect.py exits 0 (complete), 2 (jobs to drain: the normal case here) or 1 (no good job:
    also a sample to drain); any of these with a freshly written summary is a usable inventory. A crash
    or an unknown sample writes no summary."""
    return rc in (0, 1, 2) and fresh_summary


def jobsub_error(text):
    """The informative part of a failed jobsub command's output: drops jobsub_lite's harmless
    tracing noise (OTEL_EXPORTER_JAEGER_ENDPOINT traceback) and blank lines; the last 600 chars."""
    noise = ("tracing", "Traceback", "OTEL_", "File \"", "raise KeyError", "collector_endpoint")
    keep = [l.strip() for l in text.splitlines() if l.strip() and not any(n in l for n in noise)]
    return " | ".join(keep)[-600:] or "(no output)"


def parse_queue(text):
    """jobsub_q -af ClusterId ProcId JobStatus NumHolds JobCurrentStartDate [HoldReasonCode
    HoldReasonSubCode] GlobalJobId (jobsub appends its own columns after these). The hold codes
    are optional, so the six-field form still parses; 'hold' is (code, subcode) or None."""
    jobs = []
    for line in text.splitlines():
        f = line.split()
        if len(f) < 6 or not f[0].isdigit():
            continue
        g = 7 if len(f) > 7 and "#" in f[7] and "#" not in f[5] else 5
        if "#" not in f[g]:
            continue
        schedd = f[g].split("#")[0]
        num = lambda x: int(x) if x.isdigit() else 0  # noqa: E731
        hold = (num(f[5]), num(f[6])) if g == 7 and f[5].isdigit() else None
        jobs.append({"cluster": f[0], "proc": int(f[1]), "status": num(f[2]), "holds": num(f[3]),
                     "start": num(f[4]), "hold": hold, "key": f"{f[0]}@{schedd}"})
    return jobs


def parse_submit(text, njobs):
    """The cluster of a drain submission: ('<cluster>@<schedd>', None) or (None, reason)."""
    m = re.findall(r"^(\d+) job\(s\) submitted to cluster (\d+)\.", text, re.M)
    if not m:
        return None, "no 'job(s) submitted to cluster' line"
    n, c = m[-1]
    if int(n) != njobs:
        return None, f"{n} jobs submitted, {njobs} asked"
    s = re.findall(rf"\b{c}\.\d+@(jobsub\d+\.fnal\.gov)", text)
    return f"{c}@{s[-1] if s else '?'}", None


# ---------------------------------------------------------------- actions
class Driver:
    def __init__(self, a):
        self.a = a
        os.makedirs(STATE_DIR, exist_ok=True)
        self.qfail = 0
        self.tok_ok = None      # time of the last good token renewal
        self.tok_err = None     # error of the last failed renewal
        self.path = os.path.join(STATE_DIR, "state.json")
        self.state = json.load(open(self.path)) if os.path.exists(self.path) else \
            {"stage": 0, "samples": {}, "stopped": None, "removed": [], "created": now()}

    def log(self, msg):
        line = f"{now()} {msg}"
        print(line, flush=True)
        if not self.a.dry:
            with open(os.path.join(STATE_DIR, "driver.log"), "a") as f:
                f.write(line + "\n")

    def save(self):
        if self.a.dry:
            return
        tmp = self.path + ".tmp"
        with open(tmp, "w") as f:
            json.dump(self.state, f, indent=1)
        os.replace(tmp, self.path)

    def mail(self, subject, body):
        if not self.a.mail or self.a.dry:
            return
        msg = f"To: {self.a.mail}\nSubject: [nummfit drains] {subject}\n\n{body}\n"
        try:
            subprocess.run(["/usr/sbin/sendmail", "-t"], input=msg, text=True, timeout=60)
        except Exception as e:  # noqa: BLE001 - a mail failure must not stop the drains
            self.log(f"mail failed: {e}")

    def sd(self, s):
        return self.state["samples"].setdefault(s, {"rounds": [], "done": False, "pending_submit": None})

    def original_clusters(self):
        out = {}
        for line in open(SNAPF):
            m = re.match(r"^(\S+) .* cluster=(\d+)", line)
            if m:
                out[m.group(1)] = m.group(2)
        return out

    def token(self, force=False):
        """Renew the bearer token (htgettoken --nooidc: uses the vault token, never a browser).
        Only the outcome is logged, never the token. Not in --dry."""
        if self.a.dry or not (force or token_due(self.tok_ok, time.time())):
            return
        try:
            r = subprocess.run(HTGETTOKEN, capture_output=True, text=True, timeout=180, stdin=subprocess.DEVNULL)
            ok, why = r.returncode == 0, f"rc {r.returncode}: {jobsub_error(r.stderr + chr(10) + r.stdout)[-200:]}"
        except (subprocess.TimeoutExpired, OSError) as e:
            ok, why = False, f"{type(e).__name__}: {e}"
        if ok:
            if self.tok_ok is None or self.tok_err:
                self.log("bearer token renewed (htgettoken --nooidc); renewing every "
                         f"{TOKEN_MIN} min from now on, logged only on failure")
            self.tok_ok, self.tok_err = time.time(), None
        else:
            self.tok_err = why
            self.log(f"token renewal failed ({why}); vault token expired? (browser login: run htgettoken "
                     "without --nooidc in your shell)")

    def queue(self):
        self.token()
        cmd = ["jobsub_q", "-G", "nova", "--constraint", f'Owner=="{USER}"',
               "-af", "ClusterId", "ProcId", "JobStatus", "NumHolds", "JobCurrentStartDate",
               "HoldReasonCode", "HoldReasonSubCode", "GlobalJobId"]
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=600, stdin=subprocess.DEVNULL)
            ok, why = r.returncode == 0 and "total;" in r.stdout, jobsub_error(r.stdout + "\n" + r.stderr)
        except subprocess.TimeoutExpired:
            ok, why = False, "timed out after 600 s"
        if ok:
            self.qfail = 0
            return parse_queue(r.stdout)
        self.qfail += 1
        self.tok_ok = None   # renew before the next try, whatever the cause
        self.log(f"jobsub_q failed ({self.qfail} in a row); queue unknown, nothing done this cycle: {why}")
        if self.qfail >= MAX_QFAIL:
            tok = f" The driver's own token renewal also failed: {self.tok_err}." if self.tok_err else ""
            self.stop(f"jobsub_q failed {self.qfail} times in a row; last error: {why}.{tok} Usually credentials: "
                      "klist / kinit, then htgettoken -a htvaultprod.fnal.gov -i nova (browser login if asked), "
                      "then restart.")
        return None

    def remove(self, targets):
        if not targets:
            return
        for k in range(0, len(targets), 100):
            chunk = targets[k:k + 100]
            cons = f'Owner=="{USER}" && (' + " || ".join(
                f'(ClusterId=={j["cluster"]} && ProcId=={j["proc"]})' for j, _ in chunk) + ")"
            for j, why in chunk:
                self.log(f"remove {j['cluster']}.{j['proc']} ({j['key'].split('@')[1]}): {why}")
            if self.a.dry:
                continue
            r = subprocess.run(["jobsub_rm", "-G", "nova", "--constraint", cons], capture_output=True, text=True, timeout=600,
                               stdin=subprocess.DEVNULL)
            self.log(f"jobsub_rm rc {r.returncode}: {jobsub_error(r.stdout + chr(10) + r.stderr)[-300:]}")
            self.state["removed"] += [{"job": f"{j['cluster']}.{j['proc']}@{j['key'].split('@')[1]}", "why": why,
                                       "at": now()} for j, why in chunk]
        self.save()

    def inventory(self, s):
        t0 = time.time()
        cmd = ["nice", PYTHON, "-I", os.path.join(HERE, "step6_collect.py"), s, "--no-parquet"]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=4 * 3600, cwd=PYROOT)
        cands = [os.path.join(nt.MERGED, s, f) for f in ("summary_inventory.json", "summary.json")]
        cands = [c for c in cands if os.path.exists(c) and os.path.getmtime(c) >= t0 - 1]
        if not inventory_ok(r.returncode, bool(cands)):
            out = (r.stderr.strip() or r.stdout.strip())[-500:]
            return None, f"inventory of {s} failed (rc {r.returncode}, fresh summary: {bool(cands)}): {out}"
        j = json.load(open(max(cands, key=os.path.getmtime)))
        fail = {str(k): (j.get("jobs", {}).get(str(k)) or {}).get("fail") for k in j["drain"]}
        return {"njobs": j["njobs"], "good": j["jobs_good"], "drain": j["drain"], "at": j["collected_at"],
                "fail": {k: v for k, v in fail.items() if v}}, None

    def submit(self, s, jobs):
        sd = self.sd(s)
        self.log(f"submit {s} round {len(sd['rounds']) + 1}: {len(jobs)} jobs")
        if self.a.dry:
            self.log(f"  (dry) bash {SUBMIT} drain {s} {' '.join(map(str, jobs[:10]))}{' ...' if len(jobs) > 10 else ''}")
            return True
        self.token()   # inventories can take long: the token may be due again
        sd["pending_submit"] = {"jobs": jobs, "at": now()}
        self.save()
        r = subprocess.run(["bash", SUBMIT, "drain", s] + [str(j) for j in jobs], capture_output=True, text=True,
                           timeout=3600, stdin=subprocess.DEVNULL)
        cl, err = parse_submit(r.stdout + r.stderr, len(jobs))
        if err:
            self.stop(f"{s}: drain submission not confirmed ({err}); see the newest "
                      f"grid_logs/drain_{s}_*.log (token? jobsub?). Check jobsub_q for stray jobs before restarting.")
            return False
        sd["rounds"].append({"jobs": jobs, "cluster": cl, "submitted": now()})
        sd["pending_submit"] = None
        self.save()
        self.log(f"  {s}: cluster {cl}")
        return True

    def stop(self, reason):
        self.state["stopped"] = {"reason": reason, "at": now()}
        self.log(f"STOP: {reason}")
        self.save()
        self.mail("STOPPED", reason + "\n\nState: " + STATE_DIR)

    def cycle(self):
        st = self.state
        if st["stopped"]:
            self.log(f"stopped earlier: {st['stopped']['reason']} (`drain_driver.py resume` clears it)")
            return False
        defer = set(st.get("defer", []))
        if st["stage"] >= len(STAGES) and not active_samples(st["stage"], st["samples"], defer)[1]:
            self.log("all stages done" + (f"; deferred: {', '.join(sorted(defer))}" if defer else ""))
            return False
        q = self.queue()
        if q is None:
            return True
        orig = self.original_clusters()
        # cluster numbers (unique per schedd; across schedds a clash among our own clusters is negligible)
        managed = set(orig.values()) | {r["cluster"].split("@")[0] for d in st["samples"].values() for r in d["rounds"]}
        gone = cleanup_targets(q, managed, time.time())
        self.remove(gone)
        gone = {(j["cluster"], j["proc"]) for j, _ in gone}
        q = [j for j in q if (j["cluster"], j["proc"]) not in gone and j["status"] not in (3, 4)]

        name = STAGES[st["stage"]][0] if st["stage"] < len(STAGES) else "-"
        samples, late = active_samples(st["stage"], st["samples"], defer)
        snaps = nt.read_snapshots()
        live_submitted = 0          # submissions this cycle of samples that ask SAM live (STAGGER)
        invs = {}
        # fewest rounds first (stable: stage order among equals), so no sample starves for a live slot
        order = sorted(samples + late, key=lambda s: len(st["samples"].get(s, {}).get("rounds", [])))
        for s in order:
            sd = self.sd(s)
            if sd["pending_submit"]:
                self.stop(f"{s}: a submission at {sd['pending_submit']['at']} has no recorded cluster (driver died?). "
                          "Look at jobsub_q and grid_logs/; add the round to state.json or clear pending_submit.")
                return False
            mine = {r["cluster"].split("@")[0] for r in sd["rounds"]} | ({orig[s]} if s in orig else set())
            n = sum(1 for j in q if j["cluster"] in mine)
            if n:
                self.log(f"{s}: {n} jobs still in the queue")
                continue
            if sd["done"]:
                invs[s] = sd["last_inventory"]
                continue
            live = not has_cache_list(snaps.get(s, {}).get("defn"))
            if live and live_submitted >= STAGGER:
                self.log(f"{s}: waiting for the next cycle (staggered: no CVMFS cache list, asks SAM live)")
                continue
            inv, err = self.inventory(s)
            if err:
                self.stop(err)
                return False
            sd["last_inventory"] = {k: inv[k] for k in ("njobs", "good", "at")}
            act, info = decide_sample(sd, inv)
            res = sd["rounds"][-1].get("result", {}) if sd["rounds"] else {}
            sam = f" ({res['sam']} SAM-lookup failures last round, drained again)" if res.get("sam") else ""
            self.log(f"{s}: {inv['good']}/{inv['njobs']} good, {len(inv['drain'])} to drain -> {act}{sam}")
            if act == "stop":
                self.stop(f"{s}: {info}")
                return False
            if act == "done":
                sd["done"] = True
                invs[s] = sd["last_inventory"]
                if s in late:       # an undeferred sample of a stage that already passed
                    li = sd["last_inventory"]
                    if li["good"] < GOOD_FRAC * li["njobs"]:
                        self.stop(f"{s} (taken up after its stage): below 95 % good: {li['good']}/{li['njobs']}")
                        return False
                    self.log(f"{s} (taken up after its stage) passed: {li['good']}/{li['njobs']}")
                    self.mail(f"{s} passed", f"{s} {li['good']}/{li['njobs']}")
            else:
                if not self.submit(s, info):
                    return False
                live_submitted += live
            self.save()
        if st["stage"] >= len(STAGES):          # only leftovers were drained
            if all(s in invs for s in late):
                tail = f" Deferred, not drained: {', '.join(sorted(defer))}." if defer else ""
                self.mail("all stages done", "Tell Claude: collect the samples (run_mc_pipeline.sh)." + tail)
                self.write_status(q)
                return False
        elif all(s in invs for s in samples):
            act, info = decide_stage(samples, invs)
            summary = ", ".join(f"{s} {invs[s]['good']}/{invs[s]['njobs']}" for s in samples)
            dfr = [s for s in STAGES[st["stage"]][1] if s in defer]
            if dfr:
                summary += "; deferred (not drained, not in the gate): " + ", ".join(dfr)
            if act == "stop":
                self.stop(f"stage {name}: {info}")
                return False
            self.log(f"stage {name} passed: {summary}")
            self.mail(f"stage {name} passed", summary)
            st["stage"] += 1
            self.save()
            if st["stage"] >= len(STAGES) and not [s for s in late if s not in invs]:
                tail = f" Deferred, not drained: {', '.join(sorted(defer))}." if defer else ""
                self.mail("all stages done", "Tell Claude: collect the samples (run_mc_pipeline.sh)." + tail)
                self.write_status(q)
                return False
            return self.cycle()        # start the next stage now
        self.write_status(q)
        return True

    def write_status(self, q):
        st = self.state
        L = [f"# Drain driver status ({now()})\n",
             f"Stage: **{STAGES[st['stage']][0] if st['stage'] < len(STAGES) else 'all done'}**; "
             f"stopped: {st['stopped']['reason'] if st['stopped'] else 'no'}; jobs removed so far: {len(st['removed'])}; "
             f"deferred: {', '.join(st.get('defer', [])) or 'none'}\n",
             "| sample | rounds (jobs → cluster) | last inventory | done |", "|---|---|---|---|"]
        for s, d in st["samples"].items():
            def rtxt(r):
                t = f"{len(r['jobs'])} → {r['cluster']}"
                if r.get("waived"):
                    return t + " (not judged: deferred)"
                if "result" in r:
                    t += f" ({100 * r['result']['ok_frac']:.0f} % ok"
                    t += f", {r['result']['sam']} SAM-lookup)" if r["result"].get("sam") else ")"
                return t
            rounds = "; ".join(rtxt(r) for r in d["rounds"])
            li = d.get("last_inventory")
            inv = "{good}/{njobs} at {at}".format(**li) if li else "-"
            done = "yes" if d["done"] else ("deferred" if s in st.get("defer", []) else "")
            L.append(f"| {s} | {rounds or '-'} | {inv} | {done} |")
        L.append("")
        if not self.a.dry:
            with open(os.path.join(STATE_DIR, "status.md"), "w") as f:
                f.write("\n".join(L))
        else:
            print("\n".join(L))


def adopt(a):
    d = Driver(a)
    for log in a.logs:
        text = open(log).read()
        m = re.search(r"=== (\S+) \(drain\): jobs ([\d ]+) of (\d+)", text)
        if not m:
            sys.exit(f"{log}: not a drain log")
        s, jobs = m.group(1), [int(x) for x in m.group(2).split()]
        cl, err = parse_submit(text, len(jobs))
        if err:
            sys.exit(f"{log}: {err}")
        sd = d.sd(s)
        if any(r["cluster"] == cl for r in sd["rounds"]):
            print(f"{s}: {cl} already in the state")
            continue
        sd["rounds"].append({"jobs": jobs, "cluster": cl, "submitted": "adopted from " + os.path.basename(log)})
        print(f"{s}: round {len(sd['rounds'])}, {len(jobs)} jobs, cluster {cl}")
    d.save()


def edit_state(a):
    """defer / undefer samples, or clear a stop. Only state.json changes; no grid action.
    Stop the running driver first: a running driver would overwrite the file with its own copy."""
    d = Driver(a)
    st = d.state
    names = {s for _, ss in STAGES for s in ss}
    bad = [s for s in a.logs if s not in names]
    if bad:
        sys.exit(f"unknown sample(s): {', '.join(bad)}")
    if a.cmd == "resume":
        if not st["stopped"]:
            print("not stopped")
            return
        d.log(f"resume: stop cleared by hand (was: {st['stopped']['reason']})")
        st["stopped"] = None
    elif a.cmd == "defer":
        if not a.logs:
            sys.exit("defer SAMPLE [SAMPLE ...]")
        st["defer"] = sorted(set(st.get("defer", [])) | set(a.logs))
        d.log(f"defer {' '.join(a.logs)}: skipped until undeferred (deferred now: {', '.join(st['defer'])})")
    else:
        if not a.logs:
            sys.exit("undefer SAMPLE [SAMPLE ...]")
        st["defer"] = sorted(set(st.get("defer", [])) - set(a.logs))
        for s in a.logs:
            sd = d.sd(s)
            sd["done"] = False
            if sd["rounds"]:
                sd["rounds"][-1]["waived"] = True   # its failures predate the fix (e.g. the prestage)
        d.log(f"undefer {' '.join(a.logs)}: taken up again; their last round is not judged")
    d.save()
    print(f"state saved; deferred: {', '.join(st.get('defer', [])) or 'none'}; stopped: {bool(st['stopped'])}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "adopt", "status", "defer", "undefer", "resume"])
    ap.add_argument("logs", nargs="*")
    ap.add_argument("--once", action="store_true")
    ap.add_argument("--dry", action="store_true", help="print the removals and submissions, do none, save nothing")
    ap.add_argument("--poll", type=float, default=15, help="minutes between cycles")
    ap.add_argument("--mail", help="address for stop / stage-passed mails (sendmail)")
    a = ap.parse_args()
    if a.cmd == "status":
        p = os.path.join(STATE_DIR, "status.md")
        print(open(p).read() if os.path.exists(p) else "no status yet")
        return
    if a.cmd == "adopt":
        a.dry = False
        return adopt(a)
    if a.cmd in ("defer", "undefer", "resume"):
        a.dry = False
        return edit_state(a)
    if os.environ.get("NOVA_CLAUDE_GRANTS") and not a.dry:
        sys.exit("drain_driver.py run acts on the grid: run it in your own shell on the AL9 host, not in the Claude sandbox")
    d = Driver(a)
    d.log(f"driver start (pid {os.getpid()}, dry={a.dry}, poll {a.poll} min, stage {d.state['stage']})")
    while True:
        try:
            more = d.cycle()
        except Exception as e:  # noqa: BLE001 - a crash must leave a trace and stop, not loop
            d.stop(f"driver error: {type(e).__name__}: {e}")
            raise
        if not more or a.once:
            break
        time.sleep(a.poll * 60)


if __name__ == "__main__":
    main()
