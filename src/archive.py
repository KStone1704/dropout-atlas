"""Optional labels from a local Atlas 3.2 release. Never execute external scripts."""
import ast
import re


def annotations(folder):
    source = folder / 'run'
    try:
        def mapping(name, token, end):
            text = (source / name).read_text().split(token, 1)[1].split(end, 1)[0]
            return ast.literal_eval('{' + text + '}')
        notes = mapping('sky.js', 'const notes={', '\n  };')
        examples = mapping('inspector.js', 'function examples(){\n const e={', '\n }')
        content = (source / 'atlas.js').read_text()
        first = re.search(r"pick:sky\?'([A-Z]\d+-\d+)'", content)[1]
        pilot = re.search(r"V.pick=regional\(v\)===.*?:'([A-Z]\d+-\d+)'", content)[1]
        return dict(notes=notes, examples=examples, first=first, pilot=pilot)
    except (OSError, IndexError, TypeError, SyntaxError, ValueError):
        return dict(notes={}, examples={}, first='', pilot='')
