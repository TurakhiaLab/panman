#!/usr/bin/env python3
"""Rewrite PanGraph v1 (Rust) JSON into the v0.7.3 layout panmanUtils parses.

v1 stores paths/blocks/nodes as objects keyed by u64 hashes, with per-block
edits keyed by node id.  v0.7.3 stores paths/blocks as arrays, with per-block
edits keyed by (sequence name, occurrence number).  The occurrence number is
not present in v1 and is recomputed here by walking each path in node order,
which is exactly how panmanUtils derives the number it looks up with.

v1 also dropped blocks[].gaps, because a v1 block is a consensus plus per-node
edits rather than a gapped alignment.  panmanUtils still uses the old model and
sizes its gap slot vectors solely from blocks[].gaps, so the gap layout is
re-derived here from the insertions.  With no insertions the entry is {}.
"""

import argparse
import json
import sys
from collections import defaultdict

WARNINGS = []
STATS = {"dropped": 0, "dropped_bp": 0, "rev_edits": 0, "overlap": 0}


def warn(msg):
  WARNINGS.append(msg)
  sys.stderr.write("warning: " + msg + "\n")


def die(msg):
  sys.stderr.write("error: " + msg + "\n")
  sys.exit(1)


def field(obj, names, ctx):
  for n in names:
    if n in obj:
      return obj[n]
  die("%s: none of %s present in %r" % (ctx, list(names), obj))


def read_sub(e, ctx):
  if isinstance(e, (list, tuple)):
    return int(e[0]), str(e[1])
  return int(field(e, ("pos",), ctx)), str(field(e, ("alt", "sub", "seq", "nuc"), ctx))


def read_del(e, ctx):
  if isinstance(e, (list, tuple)):
    return int(e[0]), int(e[1])
  return int(field(e, ("pos", "start"), ctx)), int(field(e, ("len", "length"), ctx))


def read_ins(e, ctx):
  if isinstance(e, (list, tuple)):
    return int(e[0]), str(e[1])
  return int(field(e, ("pos", "start"), ctx)), str(field(e, ("seq", "ins", "alt"), ctx))


def short_name(bid):
  n = int(bid)
  s = []
  for _ in range(10):
    s.append(chr(ord("A") + n % 26))
    n //= 26
  return "".join(reversed(s))


def build_block_names(raw_blocks, style):
  names = {}
  seen = {}
  for k, b in raw_blocks.items():
    key = str(b.get("id", k))
    val = key if style == "decimal" else short_name(key)
    if val in seen and seen[val] != key:
      die("block name collision: %s and %s both map to %s" % (seen[val], key, val))
    seen[val] = key
    names[key] = val
  return names


def convert(new, opts):
  raw_paths = new["paths"]
  raw_blocks = new["blocks"]
  raw_nodes = new["nodes"]

  nodes = {}
  for k, v in raw_nodes.items():
    nid = str(v.get("id", k))
    if str(k) != nid:
      warn("node key %s does not match node.id %s" % (k, nid))
    nodes[nid] = v

  names = build_block_names(raw_blocks, opts.block_names)

  items = list(raw_paths.items())
  if opts.path_order == "id":
    items.sort(key=lambda kv: int(kv[1].get("id", kv[0])))
  elif opts.path_order == "name":
    items.sort(key=lambda kv: kv[1]["name"])

  occ = {}
  rank = {}
  tot_of = {}
  paths_out = []

  for prank, (pk, p) in enumerate(items):
    pname = p["name"]
    seq_nodes = [str(x) for x in p["nodes"]]
    if not seq_nodes:
      warn("path %s has no nodes" % pname)
      continue

    counter = defaultdict(int)
    blocks_out = []
    for i, nid in enumerate(seq_nodes):
      if nid not in nodes:
        die("path %s references unknown node %s" % (pname, nid))
      nd = nodes[nid]
      bkey = str(nd["block_id"])
      if bkey not in names:
        die("node %s references unknown block %s" % (nid, bkey))
      if nid in occ:
        die("node %s appears in more than one path" % nid)
      if "path_id" in nd and str(nd["path_id"]) != str(p.get("id", pk)):
        warn("node %s claims path_id %s but is listed under path %s"
             % (nid, nd["path_id"], pname))

      counter[bkey] += 1
      st = nd.get("strand", "+")
      fwd = st if isinstance(st, bool) else str(st) != "-"
      occ[nid] = (pname, counter[bkey], fwd, bkey)
      rank[nid] = (prank, i)
      blocks_out.append({"id": names[bkey], "name": pname,
                         "number": counter[bkey], "strand": fwd})

    circular = bool(p.get("circular", False))
    tot = p.get("tot_len")
    tot = int(tot) if tot is not None else None
    tot_of[pname] = tot
    first = int(nodes[seq_nodes[0]]["position"][0])

    if circular:
      if tot is None:
        die("path %s is circular but has no tot_len; offset cannot be derived" % pname)
      offset = -((tot - first) % tot)
    else:
      offset = 0
      if first != 0:
        warn("linear path %s starts at %d, not 0" % (pname, first))

    entry = {"name": pname, "offset": offset, "circular": circular}
    if not opts.no_unused:
      pos = [int(nodes[n]["position"][0]) + 1 for n in seq_nodes]
      pos.append(int(nodes[seq_nodes[-1]]["position"][1]))
      entry["position"] = pos
    entry["blocks"] = blocks_out
    paths_out.append(entry)

  for nid in nodes:
    if nid not in occ:
      warn("node %s is not referenced by any path" % nid)

  by_block = defaultdict(list)
  for nid, nd in nodes.items():
    if nid in occ:
      by_block[str(nd["block_id"])].append(nid)

  blocks_out = []
  nsub = ndel = nins = 0

  for bk, b in raw_blocks.items():
    bkey = str(b.get("id", bk))
    cons = b.get("consensus", b.get("sequence"))
    if cons is None:
      die("block %s has no consensus" % bkey)
    cons = cons.upper()
    aln = {str(k): v for k, v in b.get("alignments", {}).items()}

    members = sorted(by_block.get(bkey, []), key=lambda n: rank[n])
    for nid in aln:
      if nid not in members:
        warn("block %s: alignment for node %s has no matching path entry" % (bkey, nid))

    mutate, insert, delete, positions = [], [], [], []
    gaps = defaultdict(int)
    cursor = defaultdict(int)

    for nid in members:
      pname, num, fwd, _ = occ[nid]
      desc = {"name": pname, "number": num, "strand": fwd}
      ctx = "block %s node %s" % (bkey, nid)

      ed = aln.get(nid)
      if ed is None:
        warn(ctx + ": no alignment entry, assuming no edits")
        ed = {}
      subs = sorted(read_sub(e, ctx) for e in ed.get("subs", []))
      dels = sorted(read_del(e, ctx) for e in ed.get("dels", []))
      inss = sorted(read_ins(e, ctx) for e in ed.get("inss", []))
      nsub += len(subs)
      ndel += len(dels)
      nins += len(inss)

      if not fwd and (subs or dels or inss):
        STATS["rev_edits"] += 1

      # A substituted base cannot also be deleted, so any overlap means the
      # deletion base disagrees with the substitution base.
      if opts.check and subs and dels:
        for p, _ in subs:
          if any(a <= p < a + l for a, l in dels):
            STATS["overlap"] += 1

      mutate.append([desc, [[p + opts.sub_shift, a] for p, a in subs]])
      delete.append([desc, [[p + opts.del_shift, l] for p, l in dels]])

      if inss and opts.gaps == "empty" and not opts.drop_insertions:
        die(ctx + ": --gaps empty cannot represent insertions. panmanUtils sizes "
                  "its gap slot vectors only from blocks[].gaps, so an empty entry "
                  "makes the insert replay write past the end of an empty vector. "
                  "Use --gaps derive, or --drop-insertions to discard them.")

      if opts.gaps == "empty":
        STATS["dropped"] += len(inss)
        STATS["dropped_bp"] += sum(len(s) for _, s in inss)
        insert.append([desc, []])
      else:
        # v1 does not align insertions across sequences, so the column layout
        # panman needs is chosen here: overlay left-justifies every occurrence
        # at offset 0, private gives each occurrence its own slice.
        run = defaultdict(int)
        ins_out = []
        for p, s in inss:
          a = p + opts.ins_shift
          if a > len(cons):
            die(ctx + ": insert anchor %d exceeds consensus length %d" % (a, len(cons)))
          base = cursor[a] if opts.ins_layout == "private" else 0
          ins_out.append([[a, base + run[a]], s])
          run[a] += len(s)
        insert.append([desc, ins_out])
        for a, total in run.items():
          if opts.ins_layout == "private":
            cursor[a] += total
          else:
            gaps[a] = max(gaps[a], total)

      p0, p1 = (int(x) for x in nodes[nid]["position"][:2])
      if not opts.no_unused:
        positions.append([desc, [p0 + 1, p1]])

      if opts.check:
        want = len(cons) + sum(len(s) for _, s in inss) - sum(l for _, l in dels)
        tot = tot_of.get(pname)
        got = (p1 - p0) % tot if tot else p1 - p0
        if got == 0 and tot == want:
          got = want
        if got != want:
          warn(ctx + ": node spans %d bases but consensus+edits gives %d "
                     "(edit schema or coordinate base is likely wrong)" % (got, want))

    layout = cursor if opts.ins_layout == "private" else gaps
    out = {"id": names[bkey], "sequence": cons,
           "gaps": {str(k): v for k, v in sorted(layout.items())},
           "mutate": mutate, "insert": insert, "delete": delete}
    if not opts.no_unused:
      out["positions"] = positions
    blocks_out.append(out)

  sys.stderr.write("converted %d paths, %d blocks, %d nodes "
                   "(%d subs, %d dels, %d inss)\n"
                   % (len(paths_out), len(blocks_out), len(occ), nsub, ndel, nins))
  if STATS["rev_edits"]:
    sys.stderr.write("note: %d reverse-strand nodes carry edits, passed through "
                     "in block-forward coordinates\n" % STATS["rev_edits"])
  if STATS["overlap"]:
    warn("%d substitutions fall inside a deleted range, which is impossible in "
         "consistent data; --del-shift is probably wrong relative to --sub-shift"
         % STATS["overlap"])
  if STATS["dropped"]:
    warn("DISCARDED %d insertions totalling %d bases; the converted graph no "
         "longer represents that sequence" % (STATS["dropped"], STATS["dropped_bp"]))
  return {"paths": paths_out, "blocks": blocks_out}


def main():
  ap = argparse.ArgumentParser(description=__doc__,
                               formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument("input")
  ap.add_argument("-o", "--output", default="-")
  ap.add_argument("--block-names", choices=("decimal", "short"), default="decimal",
                  help="u64 block id as a decimal string, or a 10-char A-Z name")
  ap.add_argument("--path-order", choices=("id", "name", "file"), default="id")
  ap.add_argument("--sub-shift", type=int, default=1,
                  help="added to sub positions; v1 is 0-based, panman expects 1-based")
  ap.add_argument("--del-shift", type=int, default=1)
  ap.add_argument("--ins-shift", type=int, default=0,
                  help="0 if v1 Ins.pos means 'before consensus[pos]', else 1")
  ap.add_argument("--gaps", choices=("derive", "empty"), default="derive",
                  help="derive the gap table from insertions (default), or force "
                       "every entry to {}; empty requires --drop-insertions if any "
                       "insertion exists, since panman cannot represent one without "
                       "a gap slot to write it into")
  ap.add_argument("--ins-layout", choices=("overlay", "private"), default="overlay",
                  help="overlay: every occurrence starts at offset 0, gap width is "
                       "the max. private: each occurrence gets its own slice, gap "
                       "width is the sum")
  ap.add_argument("--drop-insertions", action="store_true",
                  help="with --gaps empty, discard insertions instead of erroring")
  ap.add_argument("--no-unused", action="store_true",
                  help="omit path.position and block.positions, which panman ignores")
  ap.add_argument("--check", action="store_true", default=True)
  ap.add_argument("--no-check", dest="check", action="store_false")
  ap.add_argument("--indent", type=int, default=None)
  ap.add_argument("--strict", action="store_true", help="exit nonzero on warnings")
  opts = ap.parse_args()

  with open(opts.input) as f:
    new = json.load(f)
  for k in ("paths", "blocks", "nodes"):
    if k not in new:
      die("input has no top-level %r; this does not look like pangraph v1" % k)

  old = convert(new, opts)

  if opts.output == "-":
    json.dump(old, sys.stdout, indent=opts.indent)
    sys.stdout.write("\n")
  else:
    with open(opts.output, "w") as f:
      json.dump(old, f, indent=opts.indent)
      f.write("\n")

  if WARNINGS and opts.strict:
    sys.exit(1)


if __name__ == "__main__":
  main()