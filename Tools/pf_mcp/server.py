"""psamr-plotfiles: a read-only MCP server over AMReX plotfiles (PSAMR, PeleC, PeleLMeX).

Run by an MCP client over stdio:
    /path/to/.venv/bin/python /path/to/server.py

Environment:
    PF_MCP_ROOTS   colon-separated directories the server may read below
                   (default: the user's home directory).  Anything outside is refused.
"""
import os
import sys
from typing import Annotated, Literal

from pydantic import Field

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mcp.server.mcpserver import MCPServer  # noqa: E402
from mcp.server.mcpserver.exceptions import ToolError  # noqa: E402
from mcp.types import ToolAnnotations  # noqa: E402
import functools  # noqa: E402

import ops  # noqa: E402
from plotfile import __doc__ as EXPR_DOC  # noqa: E402

ROOTS = [os.path.realpath(os.path.expanduser(r))
         for r in os.environ.get('PF_MCP_ROOTS', '~').split(':') if r]


def _path(p):
    rp = os.path.realpath(os.path.expanduser(p))
    if not any(rp == r or rp.startswith(r + os.sep) for r in ROOTS):
        raise ValueError('%s is outside the allowed roots (%s); set PF_MCP_ROOTS' % (p, ':'.join(ROOTS)))
    return rp


def _plain_errors(fn):
    """Expected failures (bad path, bad expression, cell not found) reach the client with their reason."""
    @functools.wraps(fn)
    def wrap(*a, **k):
        try:
            return fn(*a, **k)
        except (ValueError, FileNotFoundError, NotADirectoryError, KeyError, IndexError) as e:
            raise ToolError(str(e)) from e
    return wrap


RO = ToolAnnotations(read_only_hint=True, destructive_hint=False, idempotent_hint=True, open_world_hint=False)

server = MCPServer(
    name='psamr-plotfiles',
    version='0.1.0',
    instructions=(
        'Read-only analysis of AMReX plotfiles (PSAMR, PeleC, PeleLMeX output). '
        'Start with plotfile_info to learn the component names, then use stats, integrate, '
        'find_cells, cell_values, compare_plotfiles or time_series. All tools read box by box, '
        'so 3-D plotfiles of several GB are fine. Expressions:\n' + EXPR_DOC),
)

Path = Annotated[str, Field(description='Absolute path to a plotfile directory (the one holding Header).')]
ExprT = Annotated[str, Field(description='numpy expression over component names, e.g. "alpha1_rho1" or "e1/1e3".')]
Where = Annotated[str | None, Field(description='Optional mask expression, e.g. "alpha_1 > 0.02 and e1 < -160e3".')]
Level = Annotated[int | None, Field(description='Omit for the composite (each place from the finest level covering it); '
                                                'an integer restricts to that level, every cell, covered or not.')]
Region = Annotated[dict | None, Field(description='Optional physical sub-box {"lo": [x, y, z], "hi": [x, y, z]} '
                                                  '(as many coordinates as the plotfile has dimensions).')]


@server.tool(annotations=RO)
@_plain_errors
def list_plotfiles(directory: Annotated[str, Field(description='Directory to search.')],
                   pattern: Annotated[str, Field(description='Glob for plotfile directory names.')] = 'plt*',
                   recursive: bool = False, limit: int = 200) -> dict:
    """List plotfiles in a directory, sorted by simulation time, with time, step, dim and finest level."""
    return ops.list_plotfiles(_path(directory), pattern, recursive, limit)


@server.tool(annotations=RO)
@_plain_errors
def plotfile_info(path: Path) -> dict:
    """Header of one plotfile: time, dimensions, coordinate system, components, derived fields available,
    and per level the box count, cell count, fraction of the domain covered, index domain and dx."""
    return ops.info(_path(path))


@server.tool(annotations=RO)
@_plain_errors
def stats(path: Path, expr: ExprT, where: Where = None, level: Level = None, region: Region = None) -> dict:
    """Min (with its cell), max (with its cell), mean, volume-weighted mean, count and non-finite count of an
    expression over the cells where `where` holds, per level and over all levels."""
    return ops.stats(_path(path), expr, where, level, region)


@server.tool(annotations=RO)
@_plain_errors
def integrate(path: Path, expr: ExprT, where: Where = None, level: Level = None, region: Region = None) -> dict:
    """Volume integral of an expression (expr * cell volume, summed), over the composite by default.
    Example: liquid mass = integrate(expr="alpha1_rho1"); liquid mass below -160 kJ/kg =
    integrate(expr="alpha1_rho1", where="e1 < -160e3")."""
    return ops.integrate(_path(path), expr, where, level, region)


@server.tool(annotations=RO)
@_plain_errors
def find_cells(path: Path,
               where: Annotated[str, Field(description='Mask expression selecting the cells.')],
               sort_by: Annotated[str | None, Field(description='Expression to rank the cells by.')] = None,
               descending: bool = True,
               limit: Annotated[int, Field(description='How many cells to return (max 500).')] = 20,
               level: Level = None,
               show: Annotated[list[str] | None, Field(description='Further expressions to report for each cell.')] = None,
               region: Region = None) -> dict:
    """Count the cells where a condition holds (per level, with their index range), and return the worst
    `limit` of them ranked by `sort_by`, each with level, index, position, level-0 parent and the values asked for."""
    return ops.find_cells(_path(path), where, sort_by, descending, limit, level, show, region)


@server.tool(annotations=RO)
@_plain_errors
def cell_values(path: Path,
                level: Annotated[int | None, Field(description='Level of the cell (required with ijk).')] = None,
                ijk: Annotated[list[int] | None, Field(description='Cell index on that level.')] = None,
                point: Annotated[list[float] | None, Field(description='Physical point; the finest level holding it is used '
                                                                       'unless level is given.')] = None) -> dict:
    """Every component, and the derived PSAMR fields (ke, e1, e2, rho1, rho2), of one cell,
    and whether a finer level covers it."""
    return ops.cell(_path(path), level, ijk, point)


@server.tool(annotations=RO)
@_plain_errors
def compare_plotfiles(path_a: Path, path_b: Path,
                      components: Annotated[list[str] | None, Field(description='Components to compare; default all shared.')] = None,
                      level: Annotated[int | None, Field(description='One level only; default every level both have.')] = None,
                      top: Annotated[int, Field(description='Worst cells to report per component.')] = 3) -> dict:
    """Cell-by-cell difference of two plotfiles, like AMReX fcompare: per level and component the number of
    differing cells, the largest absolute difference, that over the level's largest |A| (fcompare's relative
    column), the largest pointwise relative difference, and the worst cells. Says whether the two are bitwise identical.
    Works when the box layouts differ (compares where both have data)."""
    return ops.compare(_path(path_a), _path(path_b), components, level, top)


@server.tool(annotations=RO)
@_plain_errors
def time_series(expr: ExprT,
                reduce: Literal['integral', 'count', 'min', 'max', 'mean', 'volume_mean'] = 'integral',
                paths: Annotated[list[str] | None, Field(description='Plotfiles, in order.')] = None,
                directory: Annotated[str | None, Field(description='Or a directory to list (sorted by time).')] = None,
                pattern: str = 'plt*', where: Where = None, level: Level = None, region: Region = None) -> dict:
    """One number per plotfile against time: an integral, count, min, max or mean of an expression,
    e.g. the liquid inventory or the count of rootless cells through a run."""
    if paths is not None:
        paths = [_path(p) for p in paths]
    if directory is not None:
        directory = _path(directory)
    return ops.series(paths, directory, pattern, expr, reduce, where, level, region)


if __name__ == '__main__':
    server.run('stdio')
