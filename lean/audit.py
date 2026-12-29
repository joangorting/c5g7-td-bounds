from pathlib import Path
import re,sys,hashlib
expected='dotMono dotScale dotCap eulerPolygon continuousComparison bernMono bernScale quinticNonnegative degreeSix barrier rationalEnvelope compareGap gapEnd chaining fissionRatio ratioCap twoGroup eulerBlock'.split()
s=Path('Comparison.lean').read_text()
if re.search(r'\b(axiom|admit|sorry|sorryAx|native_decide|Classical|unsafe|partial|implemented_by|extern|Mathlib)\b',s):
    raise ValueError('forbidden token')
if re.findall(r'^theorem (\w+)',s,re.M)!=expected or hashlib.sha256(s.encode()).hexdigest()!=Path('source.sha256').read_text().strip():
    raise ValueError('theorem or source mismatch')
if len(sys.argv)>1:
    lines=Path('axioms.log').read_text().splitlines()
    if len(lines)!=len(expected):raise ValueError('incomplete audit')
    for name,l in zip(expected,lines):
        if not re.fullmatch("'TD."+name+"' (does not depend on any axioms|depends on axioms: \\[(propext|Quot.sound)(, (propext|Quot.sound))*\\])",l):
            raise ValueError(l)
else:
    Path('Check.lean').write_text('import Comparison\n'+''.join('#print axioms TD.'+n+'\n' for n in expected))
    Path('roots').write_text(' '.join('TD.'+n for n in expected))
