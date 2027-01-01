"""A compact terminal wordmark. No licensing or time-dependent behavior."""
import shutil
import sys
import textwrap
import unicodedata

CITATION = ('Xu, Q.; Du, Y. NEFlow: Automated Conformer-Weighted NMR and ECD Workflows '
            'for Natural Product Structure Elucidation on Slurm Clusters. '
            'ChemRxiv 2026. DOI: 10.26434/chemrxiv.15015330/v1.')
ACKNOWLEDGMENT = CITATION
ART = (
    r'    _   _____________',
    r'   / | / / ____/ ____/ /___ _      __',
    r'  /  |/ / __/ / /_  / / __ \ | /| / /',
    r' / /|  / /___/ __/ / / /_/ / |/ |/ /',
    r'/_/ |_/_____/_/   /_/\____/|__/|__/',
)


def columns(text):
    return sum(0 if unicodedata.combining(c) else
               2 if unicodedata.east_asian_width(c) in ('W', 'F') else 1 for c in text)


def _pad(text, width):
    return text + ' ' * max(0, width - columns(text))


def render(width=None, *, unicode=True, script=True):
    """Keep every row below the terminal's last column to avoid auto-wrap."""
    width = width if width is not None else shutil.get_terminal_size((80, 24)).columns
    available = max(1, int(width) - 2)
    lines = []
    if available >= 48:
        inner = min(58, available - 2)
        top, bottom, side, horizontal = ('╔╗', '╚╝', '║', '═') if unicode else ('++', '++', '|', '=')
        logo_width = max(map(columns, ART))
        left = (inner - logo_width) // 2
        row = lambda text: side + _pad(text, inner) + side
        lines = [top[0] + horizontal * inner + top[1], row('')]
        lines += [row(' ' * left + s) for s in ART]
        signature = '𝓛𝔂' if unicode and script else 'Ly'
        lines += [row(''), row(' ' * (inner - columns(signature) - 3) + signature),
                  bottom[0] + horizontal * inner + bottom[1]]
    else:
        # Compact layout retains identity without a half-wrapped frame.
        lines = ['NEFlow', '𝓛𝔂' if unicode and script else 'Ly']
    lines += ['', *textwrap.wrap('Please cite:', width=available),
              *textwrap.wrap(CITATION, width=available,
                             break_long_words=False, break_on_hyphens=False), '']
    return '\n'.join(lines)


def startup_banner():
    encoding = getattr(sys.stdout, 'encoding', None) or 'ascii'
    try:
        '╔═║𝓛𝔂'.encode(encoding)
        supported = True
    except (UnicodeError, LookupError):
        supported = False
    return render(unicode=supported)
