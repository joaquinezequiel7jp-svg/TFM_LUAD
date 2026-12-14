#!/usr/bin/env python3
# construir_memoria.py (2026-12-13): numera las citas [@Clave] por orden de aparición (Vancouver), arma la bibliografía
# desde memoria/bibliografia.md y escribe memoria_bloques.json para construir_memoria.js. Uso: python3 construir_memoria.py <fuente.md> <bibliografia.md>
import re, sys, json
fuente, bib = sys.argv[1], sys.argv[2]
refs = {}
for l in open(bib, encoding='utf-8'):
    if l.startswith('| ') and not l.startswith('| Clave') and not l.startswith('|---'):
        c = [x.strip() for x in l.split('|')[1:-1]]
        if len(c) >= 2 and c[0]: refs[c[0]] = c[1]
texto = open(fuente, encoding='utf-8').read()
orden = []; faltan = set()
def numerar(m):
    claves = re.findall(r'\[@([^\]]+)\]', m.group(0)); ns = []
    for k in claves:
        if k not in refs: faltan.add(k)
        if k not in orden: orden.append(k)
        ns.append(orden.index(k) + 1)
    ns = sorted(set(ns)); partes = []; i = 0
    while i < len(ns):
        j = i
        while j + 1 < len(ns) and ns[j + 1] == ns[j] + 1: j += 1
        partes.append(f"{ns[i]}–{ns[j]}" if j - i >= 2 else ", ".join(str(x) for x in ns[i:j + 1])); i = j + 1
    return "[" + ", ".join(partes) + "]"
texto = re.sub(r'\[@[^\]]+\](?:\s*\[@[^\]]+\])*', numerar, texto)
if faltan: sys.exit("Claves sin referencia en bibliografia.md: " + ", ".join(sorted(faltan)))
bloques = []; meta = []
for l in texto.split('\n'):
    if l.startswith('% '): meta.append(l[2:]); continue
    if not l.strip(): continue
    m = re.match(r'^(#{1,3}) (.*)', l)
    if m: bloques.append({'t': 'h' + str(len(m.group(1))), 'x': m.group(2)}); continue
    if l.startswith('|'):
        celdas = [c.strip() for c in l.strip().strip('|').split('|')]
        if all(re.fullmatch(r'-+', c) for c in celdas): continue
        if bloques and bloques[-1]['t'] == 'tabla': bloques[-1]['filas'].append(celdas)
        else: bloques.append({'t': 'tabla', 'filas': [celdas]})
        continue
    m = re.match(r'^!\[[^\]]*\]\(([^)]+)\)', l)
    if m: bloques.append({'t': 'img', 'src': m.group(1)}); continue   # 14/12: figuras
    if re.match(r'^(Tabla|Figura) [A-Z]?\d+\.', l): bloques.append({'t': 'leyenda', 'x': l}); continue
    m = re.match(r'^- (.*)', l)
    if m: bloques.append({'t': 'li', 'x': m.group(1)}); continue
    m = re.match(r'^(\d+)\. (.*)', l)
    if m: bloques.append({'t': 'ol', 'x': m.group(2)}); continue
    bloques.append({'t': 'p', 'x': l})
# 14/12: los anexos (desde el primer '# Anexo') van después de la bibliografía
ia = next((i for i, x in enumerate(bloques) if x['t'] == 'h1' and x['x'].startswith('Anexo')), len(bloques))
anexos = bloques[ia:]; bloques = bloques[:ia]
bloques.append({'t': 'h1', 'x': 'Bibliografía'})
for i, k in enumerate(orden): bloques.append({'t': 'ref', 'x': f"{i + 1}. {refs[k]}"})
bloques.extend(anexos)
json.dump({'meta': meta, 'bloques': bloques}, open('memoria_bloques.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=0)
print(f"{len(orden)} referencias citadas; {len(bloques)} bloques")
