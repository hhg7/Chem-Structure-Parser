#!/usr/bin/env python3
"""Send all of Chem::Structure::Parser's Parser.xs and Parser.pm to Kimi K3.1 Pro
on MindRouter, to look for bugs.

The two files are cut into functions and sent in batches of whole functions. Each
batch also carries, as context, the helpers its functions call. This script looks
up each line of code that Kimi quotes; it does not test the findings.

	python3 parser.kimi3.1pro.check.py                    # the whole module
	python3 parser.kimi3.1pro.check.py --only cif_next,run_key
	python3 parser.kimi3.1pro.check.py --dry-run          # send nothing

Replies are kept in ~/.cache/parser-kimi/replies, so a run that stops can be
started again and only the missing requests are sent. The API key is read from
$MINDROUTER_API_KEY. The script needs the openai package and no other file.
Adapted from the bug half of ~/Scripts/stats/likerr.kimi3.1pro.check.py."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

REPO = str(Path(__file__).resolve().parent)
XS = "Parser.xs"
PM = "lib/Chem/Structure/Parser.pm"
CACHE = Path.home() / ".cache/parser-kimi"

BASE_URL = "https://mindrouter.uidaho.edu/v1"

# MindRouter drops old ids when it upgrades a model; a 404 "model_not_found"
# means this one is stale. GET /v1/models lists the current ids.
MODEL = "moonshotai/kimi-k3.1-pro"

# Thinking cannot be turned off for this model. GET /v1/models gave its levels
# on 2026-12-26: low, high, max. The server uses max when none is named.
EFFORTS = ("low", "high", "max")

# Seconds without a byte before a request is given up. A guess: the reply is
# streamed, thinking included, so only the wait for the first byte is long.
TIMEOUT = 1800

# Characters of functions to review, and of context, in one request. Choices,
# not limits of the model: LikeR.xs ran 2.7 characters to a token, so a full
# request is about 130,000 of the 1,048,576 tokens. Smaller batches get a closer
# reading and take more requests.
REVIEW_CHARS = 200_000
CONTEXT_CHARS = 150_000


# ---- cutting the two files into functions

def without_comments(code):
	"""Return C code with each comment made a space."""
	return re.sub(r"/\*.*?\*/|//[^\n]*", " ", code, flags=re.S)


class Unit:
	"""Consecutive lines of one file: a function with its comment, a macro block, a POD section."""

	def __init__(self, file, first, lines, kind):
		self.file, self.first, self.lines, self.kind = file, first, lines, kind # kind: "c", "xsub", "perl" or "pod"
		self.text = "\n".join(lines)
		self.names = self.defined()
		self.calls = set() # the units whose names this one uses
		self.callers = set()
		self.title = f"{file}: {', '.join(self.names[:3]) or 'lines'} ({first}-{first + len(lines) - 1})"

	def defined(self):
		"""Return the names this unit defines, in order."""
		if self.kind == "xsub":
			found = re.findall(r"^(?:[A-Za-z_][^\n(]*?[\s*])?(\w+)\s*\(", "\n".join(self.lines[self.head:self.head + 2]), re.M)[:1]
		elif self.kind == "perl":
			found = re.findall(r"^\s*sub\s+(\w+)", self.text, re.M)
		elif self.kind == "pod":
			found = [re.sub(r"[A-Z]<(.*)>", r"\1", self.lines[0].split(None, 1)[-1]).strip()]
		else:
			code = without_comments(self.text) # their prose, in column 0, can look like a function
			found = re.findall(r"^(?:[A-Za-z_][\w \t*]*?[\s*])?(\w+)\s*\([^;{}]*\)\s*\{", code, re.M)
			found += re.findall(r"^[ \t]*#[ \t]*define[ \t]+(\w+)", code, re.M)
			found += re.findall(r"^(?:\}|typedef\b[^;{}]*?)\s*(\w+)\s*;", code, re.M)
		return list(dict.fromkeys(found))

	@property
	def head(self):
		"""Index of the first line that is not a comment or blank."""
		return next((i for i, l in enumerate(self.lines) if re.match(r"[A-Za-z_]", l)), 0)

	def used(self):
		"""Return the names this unit may be calling."""
		if self.kind == "pod":
			return set()
		if self.kind == "perl":
			code = re.sub(r"^\s*#.*", "", self.text, flags=re.M)
			return set(re.findall(r"\b(\w+)\s*\(", code)) | set(re.findall(r"&(\w+)", code))
		return set(re.findall(r"\w+", without_comments(self.text)))

	def listing(self):
		return "\n".join(f"{n}| {line}" for n, line in enumerate(self.lines, start=self.first))


def join_small(cuts, lines):
	"""Return [(first index, end index)] with blocks that hold no function joined to the next one."""
	out = []
	start = 0
	for end in cuts:
		text = "\n".join(lines[start:end])
		# 4000 is a choice: a run of short comments and macros reads better in one piece
		if len(text) < 4000 and end != cuts[-1] and not re.search(r"^\}", text, re.M):
			continue
		out.append((start, end))
		start = end
	return out


def cut_c(lines, base):
	"""Cut C before the MODULE line: after a closing brace in column 0, and at a blank line outside a body."""
	cuts, comment, body = [], False, False
	for i, line in enumerate(lines):
		if comment:
			comment = "*/" not in line
			continue
		if line.endswith("\\"): # a macro goes on, and stays in one piece
			continue
		if line.startswith("}"):
			body = False
			cuts.append(i + 1)
			continue
		code = re.sub(r"/\*.*?\*/|//.*", "", line).rstrip()
		comment = "/*" in code
		if code.endswith("{"): # indented too: a long signature may end on an indented line
			body = True
		if not body and not line.strip():
			cuts.append(i + 1)
	cuts.append(len(lines))
	return [Unit(XS, base + a, lines[a:b], "c") for a, b in join_small(sorted(set(cuts)), lines)]


def cut_xsubs(lines, base):
	"""Cut the XS part where xsubpp does: at a line that starts in column 0 after a blank one, not
	counting the indented # comments between them, which go with the XSUB they introduce."""
	cuts = []
	for i, line in enumerate(lines):
		if i and re.match(r"[^\s#]", line):
			while i and re.match(r"[ \t]+#", lines[i - 1]):
				i -= 1
			if i and not lines[i - 1].strip():
				cuts.append(i)
	return [Unit(XS, base + a, lines[a:b], "xsub") for a, b in zip([0, *cuts], [*cuts, len(lines)])]


def cut_pm(lines):
	"""Cut Parser.pm: its code after each closing brace in column 0, its POD at each =head2."""
	units, pod = [], next(i for i, line in enumerate(lines) if re.match(r"=head1", line))
	cuts = [i + 1 for i, line in enumerate(lines[:pod]) if line.startswith("}")] + [pod]
	units += [Unit(PM, a + 1, lines[a:b], "perl") for a, b in join_small(sorted(set(cuts)), lines)]
	cuts = [i for i, line in enumerate(lines) if i > pod and re.match(r"=head[12]", line)]
	units += [Unit(PM, a + 1, lines[a:b], "pod") for a, b in zip([pod, *cuts], [*cuts, len(lines)])]
	return units


def load_units(src):
	"""Cut both files, link callers and callees, and put each POD section after its function."""
	xs = (src / XS).read_text(encoding="utf-8").split("\n")
	pm = (src / PM).read_text(encoding="utf-8").split("\n")
	module = next(i for i, line in enumerate(xs) if line.startswith("MODULE"))
	c, xsubs, perl = cut_c(xs[:module], 1), cut_xsubs(xs[module:], module + 1), cut_pm(pm)
	# every line must be in exactly one unit, or part of the package would go unread
	assert sum(len(u.lines) for u in c + xsubs) == len(xs) and sum(len(u.lines) for u in perl) == len(pm)
	home = {"c": {}, "perl": {}} # C code can call only C; perl code can call perl and the XSUBs
	for unit in c:
		for name in unit.names:
			home["c"].setdefault(name, unit)
	for unit in xsubs + [u for u in perl if u.kind == "perl"]:
		for name in unit.names:
			home["perl"][name] = unit # a perl sub wins over the XSUB of the same name
	units = c + xsubs + [u for u in perl if u.kind == "perl"]
	for unit in units:
		table = home["perl" if unit.kind == "perl" else "c"]
		unit.calls = {table[n] for n in unit.used() if n in table and table[n] is not unit}
		for callee in unit.calls:
			callee.callers.add(unit)
	documented = {}
	for unit in units:
		for name in unit.names:
			if unit.kind != "c":
				documented[name] = unit
	after, rest = {}, []
	for unit in (u for u in perl if u.kind == "pod"):
		owner = documented.get(unit.names[0])
		after.setdefault(owner, []).append(unit) if owner else rest.append(unit)
	return [u for unit in units for u in (unit, *after.get(unit, []))] + rest


def make_batches(units):
	"""Return [(units to review, context units)]."""
	batches, size = [[]], 0
	for unit in units:
		if batches[-1] and size + len(unit.text) > REVIEW_CHARS:
			batches.append([])
			size = 0
		batches[-1].append(unit)
		size += len(unit.text)
	out = []
	for batch in batches:
		wanted = {callee for unit in batch for callee in unit.calls} - set(batch)
		context, size = [], 0
		for unit in sorted(wanted, key=lambda u: (len(u.text), u.first)): # short ones first, so most fit
			if size + len(unit.text) <= CONTEXT_CHARS:
				context.append(unit)
				size += len(unit.text)
		out.append((batch, sorted(context, key=lambda u: (u.file, u.first))))
	return out


# ---- what the model is asked

PROMPT = r"""Chem::Structure::Parser is a Perl XS module that reads macromolecular structure files, PDB \
and mmCIF, and computes properties from the coordinates. Parser.xs holds the C and the XSUBs, \
lib/Chem/Structure/Parser.pm the perl code and the POD. You get part of these two files: the units \
marked REVIEW are your job, and the units marked CONTEXT are helpers they call, given only so that \
you can follow the calls. Lines are numbered as "123| code"; the numbers are those of the file and \
not part of it. "called by" names the callers of a unit.

Conditions the code must meet: perl 5.10.1 to 5.44, threaded or not, with -DDEBUGGING or not; NV as \
double, long double or __float128; IV of 32 or 64 bits; Linux, Cygwin, Windows, Solaris and the \
BSDs; C99, with CSP_RESTRICT used only where nothing aliases. nv_* names are macros for the libm \
function of NV's width. SAVEDESTRUCTOR_X and SAVEFREEPV release at LEAVE, also after a croak. The \
input is a file from anywhere: truncated, malformed or hostile text must give an answer or a clean \
error. The same structure must come back equal from its PDB file and its mmCIF file. The references \
are the wwPDB format documents, gemmi 0.7.5 and Biopython 1.85 for reading, mdtraj 1.11.1 for the \
surface, DSSP and torsions, and whatever source a comment names.

Find real defects in the REVIEW units: a wrong number, a crash, a leak, use of freed memory, a read \
or write out of bounds, integer overflow, undefined behavior, a restrict violation, an error path \
that leaves state behind, a build failure on one of the platforms above, input that is accepted and \
silently misread, the two formats giving different structures, or a result that differs from its \
reference without the code or POD saying so. Also report POD or a comment that the code contradicts.

Rules:
- Trace the code before reporting: follow the values from the caller's arguments or the file's text \
to the defect, and check that no earlier test already rules the input out. Give the concrete input \
and the wrong result. You cannot run anything, so never state a result as observed.
- A comment that explains a departure from a reference or a convention records a decision. Do not \
report it.
- These are known; do not report them: missing_residues has no upper limit, on purpose; the mmCIF \
reader passes a two-character charge field that is not a charge through; the mmCIF reader keeps one \
character of an insertion code.
- Do not report style, naming, speed, missing features, or what might happen if the code were changed.
- If a finding depends on code that was not sent, or on perl API behavior you are not sure of, set \
certainty to "possible" and name what it depends on.
- file is Parser.xs or lib/Chem/Structure/Parser.pm, and line is the number of the first line you quote.
- code_quote must be copied exactly: one to five consecutive lines at the defect, without the numbers.
- reproduce is a short, complete perl script that shows the defect, or an empty string if none can.
- severity is "high" for a crash, memory corruption or a wrong number from ordinary data, "medium" \
for wrong behavior on unusual input, and "low" for the rest.
- Report each defect once. If nothing is wrong, return an empty list. Do not invent findings."""

STRING = {"type": "string"}
BUG_FIELDS = {
	"title": STRING,
	"file": {"type": "string", "enum": [XS, PM]},
	"line": {"type": "integer"},
	"code_quote": STRING,
	"kind": {"type": "string", "enum": ["wrong number", "memory", "undefined behavior", "portability", "wrong behavior", "documentation"]},
	"severity": {"type": "string", "enum": ["high", "medium", "low"]},
	"certainty": {"type": "string", "enum": ["definite", "possible"]},
	"trigger": STRING,
	"explanation": STRING,
	"correction": STRING,
	"reproduce": STRING,
}


def response_format(name, fields):
	"""Return the JSON schema of a reply: an object whose one member is a list of these fields."""
	item = {"type": "object", "properties": fields, "required": list(fields), "additionalProperties": False}
	return {"type": "json_schema", "json_schema": {"name": name, "strict": True, "schema": {
		"type": "object", "properties": {name: {"type": "array", "items": item}},
		"required": [name], "additionalProperties": False}}}


def message_for(batch, context):
	"""Return the text of one request."""
	sections = []
	for heading, units in (("REVIEW", batch), ("CONTEXT", context)):
		for unit in units:
			callers = sorted({c.names[0] for c in unit.callers if c.names})
			# 12 is a choice; a helper that everything uses has hundreds of callers
			by = f"\ncalled by: {', '.join(callers[:12])}{' and others' if len(callers) > 12 else ''}" if callers else ""
			sections.append(f"=== {heading}: {unit.title} ==={by}\n{unit.listing()}")
	return "\n\n".join(sections)


def ask(client, effort, label, name, fields, system, message):
	"""Send one request, or take its reply from an earlier run; return the reply as a dict."""
	request = {
		"model": MODEL,
		"messages": [{"role": "system", "content": system}, {"role": "user", "content": message}],
		"response_format": response_format(name, fields),
		"reasoning_effort": effort,
	}
	kept = CACHE / "replies" / (hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()[:24] + ".json")
	if kept.exists():
		print(f"{label}: the reply of an earlier run is used", flush=True)
		return json.loads(kept.read_text(encoding="utf-8"))
	began = told = time.time()
	print(f"{label}: sent, {len(message)} characters", flush=True)
	content, thinking, finish, usage = [], [], None, None
	# streamed, so that a long think does not look like a dead connection
	for chunk in client.chat.completions.create(**request, stream=True, stream_options={"include_usage": True}):
		usage = chunk.usage or usage
		if time.time() - told > 60:
			told = time.time()
			print(f"{label}: {told - began:.0f} s, {sum(map(len, thinking))} characters of thinking and {sum(map(len, content))} of reply so far", flush=True)
		for choice in chunk.choices:
			thinking.append(getattr(choice.delta, "reasoning_content", None) or "")
			content.append(choice.delta.content or "")
			finish = choice.finish_reason or finish
	reply = {
		"label": label, "finish": finish, "content": "".join(content), "thinking": "".join(thinking),
		"tokens_in": usage.prompt_tokens if usage else 0, "tokens_out": usage.completion_tokens if usage else 0,
	}
	print(f"{label}: {reply['tokens_in']} tokens in, {reply['tokens_out']} out, {len(reply['thinking'])} characters of thinking, {time.time() - began:.0f} s", flush=True)
	if finish == "stop": # anything else was cut short, and is worth sending again
		kept.parent.mkdir(parents=True, exist_ok=True)
		kept.write_text(json.dumps(reply, indent=1), encoding="utf-8")
	return reply


def ask_all(client, args, name, fields, system, batches):
	"""Send every batch; return (items with their batch number, notes on what failed, tokens in, tokens out)."""
	items, notes, tokens = [], [], [0, 0]

	def one(numbered):
		number, (batch, context) = numbered
		message = message_for(batch, context)
		label = f"{name} {number} of {len(batches)}"
		try:
			return label, ask(client, args.effort, label, name, fields, system, message)
		except Exception as err: # the other batches are still worth having
			print(f"{label}: failed: {type(err).__name__}: {err}", flush=True)
			return label, err

	with ThreadPoolExecutor(args.jobs) as pool:
		replies = list(pool.map(one, enumerate(batches, start=1)))
	for number, (label, reply) in enumerate(replies):
		first, last = batches[number][0][0].title, batches[number][0][-1].title
		if isinstance(reply, Exception):
			notes.append(f"Request {label} failed ({type(reply).__name__}), so nothing from {first} to {last} was checked. Run the script again to send it.")
			continue
		tokens[0] += reply["tokens_in"]
		tokens[1] += reply["tokens_out"]
		try:
			for item in json.loads(reply["content"])[name]:
				items.append({**{f: item[f] for f in fields}, "batch": number})
		except (ValueError, KeyError, TypeError):
			notes.append(f"Reply {label} is not in the requested form (finish reason {reply['finish']}), so nothing from {first} to {last} was checked:\n{reply['content'][:2000]}")
	return items, notes, tokens


# ---- checking what the model said

def squash(text):
	"""Drop white space, in which a quotation may differ from its source."""
	return re.sub(r"\s+", "", text)


def unnumbered(text):
	"""Drop line numbers copied from the listing, and blank lines at either end."""
	return re.sub(r"(?m)^\s*\d+\| ?", "", text).strip("\n")


def find_lines(quote, near, units):
	"""Return the line where quoted code starts, or None: the match closest to line near.
	The quotation may start and end inside a line."""
	wanted = [squash(line) for line in unnumbered(quote).split("\n")]
	if not any(wanted):
		return None
	hits = []
	for unit in units:
		have = [squash(line) for line in unit.lines]
		for i in range(len(have) - len(wanted) + 1):
			window = have[i:i + len(wanted)]
			if window == wanted or "".join(wanted) in "".join(window) and wanted[0] in window[0]:
				hits.append(unit.first + i)
	return min(hits, key=lambda n: abs(n - near), default=None)


# ---- reports

def block(label, text):
	"""Return one labeled entry of a report, its further lines lined up under the first."""
	return f"   {label + ':':<13}" + (str(text).strip("\n") or "(none)").replace("\n", "\n" + " " * 16)


def save(path, out, data):
	"""Write a report, and beside it the same data as JSON."""
	path.write_text("\n".join(out) + "\n", encoding="utf-8")
	path.with_suffix(".json").write_text(json.dumps(data, indent=1), encoding="utf-8")
	print(f"Saved {path}")


def report_bugs(path, header, findings, notes, batches):
	for f in findings:
		line = find_lines(f["code_quote"], f["line"], [u for u in batches[f["batch"]][0] if u.file == f["file"]])
		f["check"] = f"confirmed, {f['file']} line {line}" if line else "NOT CONFIRMED: this code is not in what was sent for review"
	order = ["high", "medium", "low"]
	# most severe first, and quotations that are not in the file last
	findings.sort(key=lambda f: (f["check"].startswith("NOT"), order.index(f["severity"]), f["certainty"] != "definite"))
	out = [f"Defects in Chem::Structure::Parser, as judged by {MODEL}", *header,
		"This script, not the model, looked up each quotation. The findings themselves are unverified, and",
		"no reproduction was run.", f"{len(findings)} findings", *(f"NOTE: {n}" for n in notes)]
	for number, f in enumerate(findings, start=1):
		out += [f"\n{number}. {f['title']}", block("Kind", f"{f['kind']}, {f['severity']}, {f['certainty']}"),
			block("Looked up", f["check"]), block("Code", f["code_quote"]), block("Trigger", f["trigger"]),
			block("Why", f["explanation"]), block("Correction", f["correction"]), block("Reproduce", f["reproduce"])]
	save(path, out, findings)


def main():
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument("--only", metavar="NAME,...", help="review only these functions, C or perl, and their POD; the helpers they call go along as context")
	parser.add_argument("--effort", choices=EFFORTS, default="high", help="how long the model thinks (default: high)")
	parser.add_argument("--jobs", type=int, default=3, help="requests under way at once (default: 3)")
	parser.add_argument("--repo", default=REPO, help=f"the package (default: {REPO})")
	parser.add_argument("--out", default=REPO, help="directory for the report (default: this script's)")
	parser.add_argument("--dry-run", action="store_true", help="write the requests to files and send nothing")
	args = parser.parse_args()

	units = load_units(Path(args.repo)) # read once, so an edit during the run cannot move the lines
	if args.only:
		wanted = {n.strip() for n in args.only.split(",")}
		missing = wanted - {n for u in units for n in u.names}
		if missing:
			sys.exit(f"No function of this name: {', '.join(sorted(missing))}")
		units = [u for u in units if wanted & set(u.names)]
	batches = make_batches(units)
	head = subprocess.run(["git", "-C", args.repo, "rev-parse", "--short", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
	edited = subprocess.run(["git", "-C", args.repo, "status", "--porcelain", "--", XS, PM], capture_output=True, text=True, check=True).stdout.splitlines()
	size = sum(len(message_for(*b)) for b in batches)
	# 2.7 characters to a token, as LikeR.xs measured
	print(f"{args.repo} at {head} with {len(edited)} of the two files uncommitted\n{len(batches)} request(s), {size} characters, about {size / 2.7 / 1000:.0f} thousand tokens", flush=True)
	if args.dry_run:
		where = CACHE / "dry-run"
		where.mkdir(parents=True, exist_ok=True)
		for number, (batch, context) in enumerate(batches, start=1):
			path = where / f"bugs.{number}.txt"
			path.write_text(PROMPT + "\n\n" + message_for(batch, context), encoding="utf-8")
			print(f"   {path}: {batch[0].title} to {batch[-1].title}, {len(context)} context units")
		return

	from openai import OpenAI # here, so that --dry-run works without it

	key = os.environ.get("MINDROUTER_API_KEY")
	if not key:
		sys.exit("No API key: set MINDROUTER_API_KEY.")
	client = OpenAI(base_url=BASE_URL, api_key=key, timeout=TIMEOUT, max_retries=2)
	started = f"{datetime.now():%Y-%m-%d %H:%M}"
	items, notes, tokens = ask_all(client, args, "bugs", BUG_FIELDS, PROMPT, batches)
	header = [f"{args.repo} at commit {head} with {len(edited)} of the two files uncommitted, read {started}",
		f"{len(batches)} request(s) at {args.effort} effort: {tokens[0]} tokens in, {tokens[1]} out"]
	stem = "parser.kimi3.1pro" + (f".{args.only.replace(',', '.').replace(' ', '')[:60]}" if args.only else "")
	report_bugs(Path(args.out) / f"{stem}.bugs.txt", header, items, notes, batches)
	if notes:
		sys.exit("Some requests failed; the report names them.")


if __name__ == "__main__":
	main()
