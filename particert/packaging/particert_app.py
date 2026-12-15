"""Entry point of the standalone PartiCert app (built with PyInstaller).

Built without a console window: output goes to a log file in the temporary
folder, and the app stops by itself a few minutes after its browser tab is
closed (or at once with the Quit button)."""

import os
import sys
import tempfile

if sys.stdout is None or sys.stderr is None:
    _log = open(os.path.join(tempfile.gettempdir(), "particert_app.log"), "w", encoding="utf-8", buffering=1)
    sys.stdout = sys.stdout or _log
    sys.stderr = sys.stderr or _log

from particert.gui import main  # noqa: E402

if __name__ == "__main__":
    main(["--exit-when-closed"] + sys.argv[1:])
