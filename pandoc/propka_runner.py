"""Isolated PROPKA CLI compatibility adapter; no changes to chemical parameters."""
import sys
from importlib.metadata import version


def main():
    # PROPKA 3.5.1 accesses self.__annotations__ in Parameters.parse_line.
    # Python 3.14 no longer exposes class annotations through the instance.
    # Upstream PR 199 / Debian bug 1123164 use type(self).__annotations__.
    # Supply the identical annotation mapping to the original parser only
    # within this child process, without editing installed dependency files.
    if sys.version_info >= (3, 14) and version("propka") == "3.5.1":
        from propka.parameters import Parameters

        original = Parameters.parse_line

        def parse_line(self, line):
            if not hasattr(self, "__annotations__"):
                self.__annotations__ = type(self).__annotations__
            return original(self, line)

        Parameters.parse_line = parse_line
        print("PanDockLab: PROPKA 3.5.1 Python 3.14 annotation compatibility adapter", file=sys.stderr)

    from propka.run import main as propka_main
    return propka_main()


if __name__ == "__main__":
    main()
