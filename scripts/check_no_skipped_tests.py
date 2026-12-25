"""Exit with 1 when a pytest JUnit report has a skipped test or no test."""

import sys
import xml.etree.ElementTree as ET


def main(argv: list[str]) -> int:
    cases = list(ET.parse(argv[1]).getroot().iter("testcase"))
    skipped = [case for case in cases if case.find("skipped") is not None]
    for case in skipped:
        reason = case.find("skipped").get("message", "")
        print(f"skipped: {case.get('name')}: {reason}")
    if not cases:
        print("no test ran")
    return 1 if skipped or not cases else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
