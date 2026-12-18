# psamr-plotfiles: an MCP server for AMReX plotfiles

A read-only server that lets an AI client (Claude Code, Claude Desktop, or another MCP client)
query AMReX plotfiles from PSAMR, PeleC or PeleLMeX through fixed, tested tools, instead of
writing a new reader script each time. It uses only numpy and reads box by box, and only
the components an expression needs, so a 3-D plotfile of several GB is fine.

## Files

- `plotfile.py`: the plotfile reader (Header, Cell_H, FABs, covered-by-finer masks) and the
  expression checker.
- `ops.py`: the analyses. These are plain Python and can be used without MCP:
  `python -c "import ops; print(ops.stats('plt00100', 'Temp'))"`
- `server.py`: the MCP wrapper, run over stdio.

## Tools

| tool | what it returns |
|---|---|
| `list_plotfiles` | the plotfiles in a directory, sorted by time |
| `plotfile_info` | header, components, derived fields, and per level the boxes, cells and coverage |
| `stats` | min and max (with the cell where each occurs), mean, volume mean, count, non-finite count |
| `integrate` | the volume integral of an expression, over the composite or one level |
| `find_cells` | the count, per level, of cells meeting a condition, plus the worst N with their values and level-0 parents |
| `cell_values` | every component of one cell (by index or by point), plus the derived fields |
| `compare_plotfiles` | an fcompare-style diff: abs, rel-to-level-max and pointwise rel; the worst cells; a bitwise yes/no |
| `time_series` | one number per plotfile against time (integral, count, min, max or mean) |

Expressions are numpy expressions over component names. You can also use `x y z i j k vol`,
and the derived fields `ke e1 e2 rho1 rho2`. The words `and`, `or` and `not` work
elementwise. Expressions are parsed and checked against a whitelist, never run as free Python.

"Composite" means each place is counted once, from the finest level that covers it.

## Checked against

- `pf_bad_cells.py` on `fu31_ca/plt_ca101428` (3-D, 3 levels): the counts of cells at the
  temperature floor are the same on each level (606, 5739, 35516).
- AMReX `fcompare` on `CO2_XC2D/plt_ctl_00040` against `plt_amr_00040`: the absolute
  differences and the relative column are the same to every printed digit.
- The composite integral of alpha1_rho1 equals the level-0 integral to round-off, because
  level 0 holds the average of the finer levels.

## Setup

```bash
cd Tools/pf_mcp
python3 -m venv .venv
.venv/bin/pip install mcp numpy
```

## Path restriction

The environment variable `PF_MCP_ROOTS` holds a colon-separated list of directories. The
server refuses any path outside them. The default is the home directory.
