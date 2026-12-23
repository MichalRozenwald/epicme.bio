#!/usr/bin/env python3
"""Assemble docs/mesmile-cd55.html from the template, the analysis JSON and the
translation files.

The Russian strings are not kept in a dictionary: they are lifted out of the
template itself, from the inner HTML of every [data-i18n] element, so the page and
the dictionary cannot drift apart. The English strings come from i18n_en.json, and
the strings only the charts use (axis labels, legends, table headers) come from
i18n_ui.json, which carries both languages.

The build fails loudly if a key is present in one language and missing in the
other, or if the template still has a placeholder it was supposed to fill.
"""
import argparse
import json
import sys
from html.parser import HTMLParser

VOID = {"br", "img", "hr", "input", "meta", "link", "source"}


class I18nExtractor(HTMLParser):
    """Collect the inner HTML of every element carrying data-i18n."""

    def __init__(self):
        super().__init__(convert_charrefs=False)
        self.out = {}
        self.stack = []          # open elements: (tag, key_or_None)
        self.capturing = None    # (key, depth, parts)

    def handle_starttag(self, tag, attrs):
        d = dict(attrs)
        if tag not in VOID:
            self.stack.append(tag)
        if self.capturing:
            self.capturing[2].append(self.get_starttag_text())
            if tag not in VOID:
                self.capturing[1].append(tag)
        elif "data-i18n" in d:
            self.capturing = [d["data-i18n"], [], []]

    def handle_startendtag(self, tag, attrs):
        if self.capturing:
            self.capturing[2].append(self.get_starttag_text())

    def handle_endtag(self, tag):
        if self.stack and self.stack[-1] == tag:
            self.stack.pop()
        if self.capturing:
            if self.capturing[1] and self.capturing[1][-1] == tag:
                self.capturing[1].pop()
                self.capturing[2].append(f"</{tag}>")
            else:
                key, _, parts = self.capturing
                self.out[key] = "".join(parts).strip()
                self.capturing = None

    def handle_data(self, data):
        if self.capturing:
            self.capturing[2].append(data)

    def handle_entityref(self, name):
        if self.capturing:
            self.capturing[2].append(f"&{name};")

    def handle_charref(self, name):
        if self.capturing:
            self.capturing[2].append(f"&#{name};")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--template", required=True)
    ap.add_argument("--data", help="analysis JSON to inline; omit for a page that "
                                   "loads its data from a separate file at runtime")
    ap.add_argument("--en", required=True)
    ap.add_argument("--ui", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    template = open(a.template, encoding="utf-8").read()
    ex = I18nExtractor()
    ex.feed(template)
    ru = ex.out
    en = json.load(open(a.en, encoding="utf-8"))
    ui = json.load(open(a.ui, encoding="utf-8"))

    only_ru = sorted(set(ru) - set(en))
    only_en = sorted(set(en) - set(ru))
    problems = []
    if only_ru:
        problems.append(f"keys in the template but not in i18n_en.json: {only_ru}")
    if only_en:
        problems.append(f"keys in i18n_en.json but not in the template: {only_en}")
    if set(ui["ru"]) != set(ui["en"]):
        problems.append("i18n_ui.json: the ru and en key sets differ: "
                        f"{sorted(set(ui['ru']) ^ set(ui['en']))}")
    overlap = (set(ru) | set(en)) & set(ui["ru"])
    if overlap:
        problems.append(f"keys defined twice, in the template and in i18n_ui.json: "
                        f"{sorted(overlap)}")
    if problems:
        for p in problems:
            print("BUILD ERROR: " + p, file=sys.stderr)
        sys.exit(1)

    i18n = {"ru": {**ru, **ui["ru"]}, "en": {**en, **ui["en"]}}
    html = template
    data = None
    if a.data:
        data = json.load(open(a.data, encoding="utf-8"))
        # every class the data actually uses must have a label in both languages
        classes = ({c["cls"] for c in data["candidates"]} |
                   {v["cls"] for v in data["validation"]})
        missing = [c for c in classes
                   if f"cls-{str(c).replace(' ', '-')}" not in i18n["ru"]]
        if missing:
            print(f"BUILD ERROR: no label for class(es) {missing}", file=sys.stderr)
            sys.exit(1)
        html = html.replace("/*__DATA__*/", json.dumps(data, ensure_ascii=False,
                                                       separators=(",", ":")))
    elif "__DATA__" in html:
        print("BUILD ERROR: the template expects --data but none was given",
              file=sys.stderr)
        sys.exit(1)

    html = html.replace("/*__I18N__*/", json.dumps(i18n, ensure_ascii=False,
                                                   separators=(",", ":")))
    if "__DATA__" in html or "__I18N__" in html:
        print("BUILD ERROR: a placeholder was not replaced", file=sys.stderr)
        sys.exit(1)

    open(a.out, "w", encoding="utf-8").write(html)
    print(f"wrote {a.out}", file=sys.stderr)
    print(f"  {len(ru)} translated prose keys + {len(ui['ru'])} chart/table keys",
          file=sys.stderr)
    if data:
        print(f"  data: {len(data['candidates'])} motifs, {len(data['per_cpg'])} CpGs, "
              f"{len(data['per_cpg_tf'])} per-CpG contributions", file=sys.stderr)
    print(f"  page size: {len(html):,} bytes", file=sys.stderr)


if __name__ == "__main__":
    main()
