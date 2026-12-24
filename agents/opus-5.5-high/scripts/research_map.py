# ruff: noqa: E501  (long sentences of the map)
"""Builds the map of every branch explored: research_map.json and progress/mapa-investigacion.html.

Sources: hand-written blocks in data/research_map/*.txt plus nodes generated from the result files.
Block format (blocks are separated by an empty line):

    @id|parent|type|state|certainty|name|cases|dates|sources separated by ';'
    one-line reason
    longer explanation

    ~idA|idB|label of a cross link

Usage: python research_map.py [--check-sources]   (from anywhere in the repository)
"""

import base64
import json
import re
import subprocess
import sys
import tomllib
import zlib
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[1]
DATA = BASE / "data"
SRC = DATA / "research_map"
STATES = {
    "V": "vivo",
    "K": "candidato",
    "O": "abierto",
    "R": "en reserva",
    "S": "resultado",
    "A": "apartado",
    "X": "descartado",
    "F": "fuera de alcance",
}
CERTAINTY = {
    "D": "demostrado",
    "L": "demostrado y comprobado en Lean",
    "C": "calculado con código",
    "E": "argumento físico o estimación",
    "M": "mezcla: parte demostrada o calculada, parte estimada",
    "B": "tomado de la bibliografía",
    "N": "no comprobado",
}
TYPES = {
    "question": "pregunta",
    "family": "familia",
    "construction": "construcción",
    "class": "clase",
    "model": "modelo",
    "vacuum": "vacío",
    "condition": "condición",
}
REP = "agents/opus-5.5-high/reports/"
SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def load(name):
    return json.loads((DATA / name).read_text())


def num(x, digits=1):
    return f"{x:.{digits}f}".rstrip("0").rstrip(".").replace(".", ",")


def handwritten():
    nodes, links = [], []
    for path in sorted(SRC.glob("*.txt")):
        for block in re.split(r"\n\s*\n", path.read_text().strip()):
            lines = block.strip().split("\n")
            if lines[0].startswith("~"):
                links += [line[1:].split("|") for line in lines]
                continue
            head = lines[0][1:].split("|")
            if not lines[0].startswith("@") or len(head) != 9 or len(lines) != 3:
                raise ValueError(
                    f"{path.name}: {lines[0][:80]} ({len(head)} fields, {len(lines)} lines)"
                )
            keys = ("id", "parent", "type", "state", "certainty", "name", "cases", "dates")
            nodes.append(
                dict(zip(keys, head, strict=False))
                | {
                    "sources": [s.strip() for s in head[8].split(";") if s.strip()],
                    "reason": lines[1],
                    "text": lines[2],
                }
            )
    return nodes, links


def node(ident, parent, kind, state, cert, name, cases, sources, reason, text, dates="24 dic"):
    return {
        "id": ident, "parent": parent, "type": kind, "state": state, "certainty": cert, "name": name,
        "cases": cases, "dates": dates, "sources": sources, "reason": reason, "text": text,
    }  # fmt: skip


# ---- the 78 contents of the A2^3 family ------------------------------------------------------------------------------

PAIR = {
    "Q": "Q", "L": "L", "e": "e", "d": "d", "u": "u", "W": "triplete débil", "8": "octete de color",
    "(2, 0, 0, -2)": "sextete de color", "(1, 0, 1, 5)": "pareja rara (color, débil y carga −5/6)",
    "(0, 0, 0, 6)": "e", "(0, 0, 1, -3)": "L", "(1, 0, 0, 2)": "d", "(1, 0, 0, -4)": "u", "(0, 1, 1, 1)": "Q",
    "(0, 0, 2, 0)": "triplete débil", "(1, 1, 0, 0)": "octete de color",
}  # fmt: skip
PLURAL = {"triplete débil": "tripletes débiles", "octete de color": "octetes de color"}


def pairs(table):
    order = ["Q", "u", "d", "L", "e"]
    named = [(PAIR[k], v) for k, v in table.items()]
    named.sort(key=lambda x: (order.index(x[0]) if x[0] in order else 9, x[0]))
    return ", ".join(f"{v} {PLURAL.get(k, k) if v > 1 else k}" for k, v in named if v)


SYM = {
    "Z2 matter parity": "la paridad de materia",
    "Z3 baryon triality": "la trialidad bariónica",
    "Z3 lepton triality": "la trialidad leptónica",
    "Z3 B + L - 2Y": "B + L − 2Y",
}
SYMJ = {"Z3 baryon triality": "la trialidad bariónica", "Z3 B+L-2Y": "la simetría B + L − 2Y"}


def join(words):
    words = list(words)
    return words[0] if len(words) == 1 else ", ".join(words[:-1]) + " y " + words[-1]


VERDICT = {
    "26": ("A", "Pierde su protector del protón: con todas las fuerzas ocultas en cuenta no se halló equilibrio con la simetría.",
           "Esto último venía de una primera cuenta que miraba solo una parte de las condiciones de equilibrio. ", "R7102"),
    "31": ("A", "El top directo y la simetría que protege al protón no caben juntos.",
           "El acoplo directo usa partículas que esa simetría deja pesadas. ", "R7098"),
    "37": ("O", "Pasa los tres filtros a la vez, pero en los vacíos buscados sobran pares extra sin masa.",
           "En tres búsquedas quedaron 16, 13 y 2 pares sin masa; en la última, además, el Higgs del top pesa. "
           "Su simetría obliga a tener tres neutrinos derechos. ", "R7098"),
    "40": ("O", "Pasa los tres filtros a la vez con tres masas elegidas. Falta buscar su vacío.",
           "Con la trialidad bariónica quedan nueve partículas neutras sin masa. ", "R7098"),
    "47": ("O", "Pasa los tres filtros a la vez y da masa a las tres familias, pero su equilibrio deja de 15 a 22 pares sin masa.",
           "Sin exigir el equilibrio completo, los quarks y los leptones de las tres familias reciben masa. Al buscar el mínimo de la "
           "energía, 10 de 10 sorteos acaban con muchos pares extra ligeros, que no se han visto. ", "R7103; R7104"),
    "55": ("O", "Pasa los tres filtros a la vez con dos masas elegidas. Falta buscar su vacío.",
           "Su punto de equilibrio con la trialidad bariónica existe, pero hay que encender dos componentes del mismo campo oculto. "
           "Quedan nueve partículas neutras sin masa. ", "R7098; R7102"),
    "65": ("O", "Pasa los tres filtros a la vez con dos masas elegidas. Falta buscar su vacío.",
           "Es el que más pares de más tiene de los siete. Quedan nueve partículas neutras sin masa. ", "R7098"),
}  # fmt: skip


def contents():
    rows = json.loads((SRC / "inputs/a2cubed_contents.json").read_text())
    own = {"0", "5", "16", "18", "27", "28", "51", "66"}
    src = [
        REP + "a2cubed-filters.md",
        "R7098-R7101",
        "informe sin integrar: local-hexality.md",
        REP + "local-a2cubed-rank.md",
        "R6522",
    ]
    groups = {
        "cx": ("X", "Las fuerzas no encajan", "Las tres fuerzas no se unen aunque se elijan todas las masas. Descartados por cálculo a un lazo.",
               "El fallo se mide en el inverso de la intensidad y el límite es 0,5. Casi todos caen por la regla 2, 3, −3: "
               "si solo sobran pares d, L y e, sus efectos no pueden compensar lo que falta. Es un cálculo a un lazo."),
        "cv": ("O", "Solo encajan con un bosón de fuerza ligero", "Las fuerzas fallan salvo si una partícula portadora de fuerza extra pesa mucho menos que la cuerda.",
               "Ocurre cuando la hipercarga sale de un grupo mayor que se rompe tarde. Es una salida legítima y se está estudiando, "
               "pero hace falta que algo fije esa masa baja."),
        "ct": ("A", "Sin un top único", "Las fuerzas pueden encajar, pero ningún Higgs da masa directa a una sola familia.",
               "El quark top pesa mucho más que los demás, así que se busca un acoplo sin campos encendidos que afecte solo a una familia. "
               "Aquí no existe a ese orden. Podría venir de un término mayor, y por eso se apartan sin descartarlos."),
        "cp": ("O", "Fuerzas y top, sin protector del protón", "Pasan las fuerzas y el top; no se conoce una simetría exacta que salve al protón.",
               "Es la misma situación que el contenido 28. El protón dependería de que ciertos términos sean pequeños. Nadie ha buscado su vacío."),
        "c3": ("O", "Pasan los tres filtros", "Fuerzas, top y protón pasan por separado. Cinco de estos siete también los pasan a la vez.",
               "Con los contenidos 27 y 51, que tienen ficha propia, son siete los que pasan todo junto. Los otros dos, 26 y 31, caen "
               "al pedir el top y la simetría del protón al mismo tiempo. Tensión abierta: un Higgs ligero protegido, masas para las tres "
               "familias y masa para todos los pares extra no se han visto nunca juntos. Son búsquedas, no una prueba de que sea imposible."),
    }  # fmt: skip
    out, count = [], Counter()
    for key, c in rows.items():
        if key in own:
            continue
        miss, light = c["forces"]["protected"][0], c["forces"]["protected, light vector"][0]
        chosen = c["forces"]["protected"][1]
        ok = miss is not None and miss <= 0.5
        lv = not ok and light is not None and light <= 0.5
        top, proton = c["rank1"] > 0, c["proton"]["passes"]
        group = (
            "c3"
            if ok and top and proton
            else "cp"
            if ok and top
            else "ct"
            if ok
            else "cv"
            if lv
            else "cx"
        )
        state = groups[group][0]
        if group == "cv" and not top:
            state = "A"
        count[group] += 1
        if group == "cx":
            reason = (
                f"Las fuerzas fallan en {num(miss)} unidades con cualquier masa; el límite es 0,5."
            )
        elif group == "cv":
            reason = "Las fuerzas solo encajan con un bosón de fuerza extra ligero" + (
                "." if top else ", y además no hay un top único."
            )
        elif group == "ct":
            reason = (
                "Las fuerzas pueden encajar, pero ningún acoplo directo da masa a una sola familia."
                + (" Una simetría exacta protegería al protón." if proton else "")
            )
        elif group == "cp":
            reason = f"Fuerzas y top directo, sí. Protector exacto del protón, no. Pide al menos {chosen} masas elegidas."
        else:
            reason = f"Pasa los tres filtros por separado. Pide al menos {chosen} masas elegidas."
        text = f"Partículas de más: {pairs(c['pairs'])}. "
        text += (
            "El Modelo Estándar es una fuerza aparte. "
            if c["factor"]
            else "El Modelo Estándar está dentro de un grupo mayor. "
        )
        if top:
            text += f"El acoplo directo del top vale {num(max(c['yt']), 2)} veces la intensidad de las fuerzas. "
        text += (
            "El bottom también es directo. "
            if c["bottom"]
            else "El bottom no es directo, que es lo deseable. "
        )
        flat = [SYM[s] for s in c["flat symmetries"] if s in SYM]
        if flat:
            text += f"En equilibrio puede conservar {join(flat)}. "
        else:
            text += "No se halló ninguna simetría protectora de orden 2 o 3 que se conserve en equilibrio. "
        refs = src
        if key in VERDICT:
            state, reason, extra, ids = VERDICT[key]
            text += extra
            refs = [*src, *(i for i in ids.split("; ") if i != "R7098")]
        elif c["joint"]:
            good = sorted({SYMJ[j[0]] for j in c["joint"] if j[1] and j[2] == "yes"})
            blocked = [j for j in c["joint"] if j[1] and j[2] != "yes"]
            if good:
                text += f"El top directo cabe junto con {join(good)}. "
            elif blocked:
                text += "El top y la simetría caben a la vez en las cargas, pero no se halló un equilibrio razonable con las dos. "
            else:
                text += (
                    "Si se conserva la simetría que protege al protón, el top directo desaparece. "
                )
        out.append(
            node(
                f"n{key}",
                group,
                "model",
                state,
                "C",
                f"Contenido {key}",
                f"{c['P']} pares extra; {c['singlets']} campos neutros",
                refs,
                reason,
                text.strip(),
            )
        )
    for g, (state, name, reason, text) in groups.items():
        out.append(
            node(
                g, "a2cont", "class", state, "C", name, f"{count[g]} contenidos", src, reason, text
            )
        )
    return out


FILTERED = {
    "ADE85C047396": ("R7106", "La búsqueda supone tres familias iguales y permite el término de masa del Higgs; otra clase de simetría no queda excluida. "),
    "B8CDD4279DA2": ("R7105; R7107", "Todas sus simetrías obligan a tener justo tres neutrinos derechos. No se halló un conjunto con Higgs ligero protegido, masa para las tres familias y masa para todos los pares a la vez. "),
    "2AD64AE1B09D": ("", "Son pocos sorteos, no una prueba. "),
    "551D40AD725A": ("R7107", "No se halló un conjunto con ese Higgs, masa para las tres familias y masa para todos los pares a la vez. "),
}  # fmt: skip


# ---- the 91 contents of the wide search ------------------------------------------------------------------------------

WIDE = {
    "B5D572C08D8E": ("O", "Puede bastar con una masa elegida; un veredicto anterior en contra se retiró al corregir la unidad de masas.", "R6859"),
    "D6119D648693": ("O", "Puede bastar con una masa elegida; un veredicto anterior en contra se retiró al corregir la unidad de masas.", "R6859"),
    "DEE022226ED3": ("A", "Necesita al menos cinco masas elegidas con cualquier vacío de hasta cuatro campos por masa.", ""),
    "847A0ABC2637": ("V", "Vivo, pero provisional: las fuerzas solo encajan con un bosón de fuerza ligero, y ese mecanismo está en revisión.", "R6859"),
    "116F192282FE": ("O", "Solo encaja las fuerzas con un bosón de fuerza ligero; está en estudio con ese mecanismo.", ""),
    "ADE85C047396": ("O", "En duda: no se halló equilibrio que rompa todo lo que sobra y conserve una simetría que salve al protón.", ""),
    "B8CDD4279DA2": ("K", "El siguiente en examen: 32 simetrías posibles para el protón, top directo y dos masas elegidas. Sin vacío completo.", ""),
    "2AD64AE1B09D": ("O", "Tiene ocho simetrías posibles para el protón; al proteger su Higgs sobró siempre una fuerza eléctrica extra.", ""),
    "551D40AD725A": ("O", "Conserva un Higgs ligero protegido con dos masas elegidas, pero al protón solo lo cuida la paridad de materia.", ""),
}  # fmt: skip


def wide():
    out = []
    for m in load("a2cubed_wide.json")["models"]:
        if not all(m["passes [P<=18, F3, F4, F5]"]):
            continue
        key, is_open = m["key"], m["force rule leaves it open"]
        src = [
            REP + "local-a2cubed-wide.md",
            "agents/opus-5.5-high/data/a2cubed_wide.json",
            "R6665",
        ]
        state = "O" if is_open else "A"
        reason = (
            "Pasa los cinco filtros y la regla de las fuerzas no lo cierra. Por estudiar."
            if is_open
            else "Pasa los cinco filtros, pero la regla de las fuerzas lo cierra salvo que haya un bosón de fuerza ligero."
        )
        text = f"Partículas de más: {pairs(m['extra pairs (l1, l2, 2T, 6Y)'])}. "
        text += (
            "El Modelo Estándar es una fuerza aparte. "
            if m["SM a separate factor"]
            else "El Modelo Estándar está dentro de un grupo mayor. "
        )
        clean = m["clean hidden groups"]
        if clean == 0:
            text += "Su grupo oculto deja materia sin pareja. "
        else:
            text += f"Tiene {clean} fuerza{'s' * (clean > 1)} oculta{'s' * (clean > 1)} que podría{'n' * (clean > 1)} fijar el dilatón. "
        text += f"Es el número {m['rank']} de la lista. "
        if key in WIDE:
            state, reason, extra = WIDE[key]
            text += "Su espectro lo confirma un segundo programa. " if extra else ""
            src = [*src, *([extra] if extra else [])]
            if key in FILTERED:
                ids, more = FILTERED[key]
                text += more
                src += [REP + "a2cubed-filters.md", *(i for i in ids.split("; ") if i)]
            elif key in ("847A0ABC2637", "116F192282FE"):
                src.append("informe sin integrar: local-light-vector.md")
            else:
                src.append("informe sin integrar: local-wide-tests.md")
        if key == "07068F5DE5B3":
            text += "Su espectro coincide en dos programas. "
            src.append("R6666")
        out.append(
            node(
                f"x{key[:6]}",
                f"w{m['case']}",
                "model",
                state,
                "C",
                f"Modelo {key[:6]}",
                f"{m['P']} pares extra",
                src,
                reason,
                text.strip(),
            )
        )
    return out


# ---- non-supersymmetric Z6-I spectra ---------------------------------------------------------------------------------


def group_name(text):
    out = []
    for part in text.replace("×", "x").split(" x "):
        m = re.fullmatch(r"([A-Z/]+)(\d+)(?:_(\d+))?", part.strip())
        if not m:
            out.append(part)
            continue
        kind, n, level = m[1], int(m[2]), (m[3] or "").translate(SUB)
        out.append(
            {
                "A": f"SU({n + 1})",
                "D": f"SO({2 * n})",
                "E": f"E{str(n).translate(SUB)}",
                "F": "F₄",
            }.get(kind, part)
            + level
        )
    return " × ".join(out)


def z6i_rows():
    fits = {}
    for rows, reason in (
        ((50, 164, 166), "Las fuerzas no se unen con ninguna masa, y la energía baja sin límite."),
        ((119, 172, 24), "Las fuerzas solo encajan con escalares ligeros además del Higgs, y la energía baja sin límite."),
        ((14, 16, 60, 93, 116, 151, 154, 157, 181, 182, 185, 190, 197), "Las fuerzas piden un triplete débil por debajo de 10 TeV, y la energía baja sin límite."),
        ((58, 143, 108, 114, 115, 177), "Las fuerzas piden nueve o más campos ligeros, y la energía baja sin límite."),
        ((92, 103, 146, 161, 169, 184, 188, 194), "Las fuerzas encajan con entre cuatro y seis campos ligeros, pero la energía baja sin límite."),
        ((10, 25, 39, 41, 46, 47, 62, 65, 75, 104, 170), "Las fuerzas encajan con dos o tres campos ligeros, pero la energía baja sin límite."),
    ):  # fmt: skip
        fits |= dict.fromkeys(rows, reason)
    slope = {103: "−7,6", 169: "−51", 172: "−9,2", 177: "−4,1"}
    out = []
    for key, s in load("e6_z6i_forces.json")["spectra"].items():
        row = int(key)
        if row == 13:
            continue
        text = f"Es un mundo de tres familias sin supersimetría. Sus fuerzas principales son {group_name(s['group'])}. "
        if row in slope:
            text += f"Las masas están calculadas: al encender un campo neutro la energía baja con pendiente {slope[row]}. "
        else:
            text += (
                "La bajada de la energía se obtiene con masas estimadas, no calculadas una a una. "
            )
        text += "No excluye un vacío con campos del tamaño de la escala de la cuerda."
        out.append(
            node(f"f{row}", "z6insusy", "model", "A", "C" if row in slope else "M", f"Espectro {row}", "",
                 [REP + "z6i-forces.md", REP + "z6i-stability.md", "R6266", "R6285" if row in slope else "R6286"], fits[row], text)
        )  # fmt: skip
    return out


# ---- siblings of S5c, Z2 x Z6-II, Z6-I lattices, census --------------------------------------------------------------


def siblings():
    rows = load("e6_siblings_top.json")
    skip = {(1, 0), (3, 0), (2, 1), (10, 1), (3, 6), (7, 3), (7, 5), (10, 7)}
    no_parity = {(2, 6), (3, 3), (3, 4), (3, 5), (5, 0), (5, 2), (7, 1), (7, 6), (13, 0)}
    direct = {(3, 7), (3, 8), (4, 1)}
    w_zero = {(2, 3), (3, 1)}
    pending = {(3, 12, 0), (3, 12, 1), (3, 15, 0), (3, 15, 1), (12, 4, 0), (12, 4, 1)}
    none = {(3, 13, 0), (3, 14, 0), (12, 3, 0)}
    src = [REP + "siblings-top.md", REP + "siblings-proton.md", "R6210", "R6212"]
    out = [
        node("hga", "hermanos", "class", "A", "C", "Grupo de los gemelos: charm tan pesado como el top", "59 contenidos", src,
             "Las reglas emparejan quarks y leptones de manera que top y charm reciben la misma masa.",
             "En la naturaleza el top pesa más de cien veces lo que el charm. Aquí las familias vienen en gemelos y una regla "
             "de selección iguala sus masas. Evitarlo exige ajustar el Higgs a mano o apagar campos concretos. No está demostrado que sea imposible en todos."),
        node("hgb", "hermanos", "class", "A", "C", "Grupo sin paridad: el protón queda desprotegido", "23 contenidos", src,
             "El top sale bien, pero no hay una paridad de materia que prohíba la desintegración del protón.",
             "La paridad de materia es una simetría de signo que distingue los quarks y leptones de los Higgs. Sin ella hay que comprobar "
             "a mano que cada término peligroso es pequeño. 17 de los 23 quedan cerrados y 6 abiertos."),
    ]  # fmt: skip
    size = Counter(tuple(json.loads(k.replace("(", "[").replace(")", "]")))[:2] for k in rows)
    for key, r in rows.items():
        a, b, c = json.loads(key.replace("(", "[").replace(")", "]"))
        if (a, b) in skip:
            continue
        twin = r["D d = H L"]
        name = f"Hermano ({a}, {b})" + (f", contenido {c + 1}" if size[a, b] > 1 else "")
        state, extra = "A", ""
        if twin:
            reason = "Top y charm salen con la misma masa por una regla de selección."
            if (a, b) in no_parity:
                extra = "Tampoco se halló una paridad de materia válida."
                reason += " Tampoco se halló una paridad que proteja al protón."
            elif (a, b) in direct:
                extra = "Tiene justo tres familias y pocos pares de más; las tres reciben masa con dos campos, y ningún ajuste dio un top único."
            elif (a, b) in w_zero:
                extra = "Se hallaron vacíos en equilibrio hasta doce campos con todos los pares pesados; no se miró en ellos si queda un Higgs ligero."
            else:
                extra = "No tuvo una búsqueda propia de vacío con un solo quark pesado."
        elif (a, b, c) in pending:
            state = "O"
            reason = "Sigue abierto sin simetría protectora; lo que falla es poner en equilibrio el vacío."
            extra = "Es uno de los seis que no quedaron cerrados."
        elif (a, b, c) in none:
            state, reason = (
                "X",
                "Ninguna elección de campos evita que el protón se desintegre deprisa. Descartado por cálculo.",
            )
            extra = "La búsqueda recorrió todas las elecciones de campos encendidos con sus reglas."
        else:
            state, reason = (
                "X",
                "Para salvar al protón hay que dejar una fuerza eléctrica de más, que no se observa. Descartado por cálculo.",
            )
            extra = "Las cargas obligan: cualquier conjunto que evite los términos peligrosos deja sin romper otra fuerza."
        dd, hh, d, ll = r["D, H, d, L"]
        q, u, e = r["Q, u, e"]
        text = f"Copias: {q} de Q, {u} de u y {e} de e; {d} de d y {ll} de L, que incluyen las tres familias y {dd} y {hh} parejas de más. {extra}"
        out.append(
            node(
                f"h{a}_{b}_{c}",
                "hga" if twin else "hgb",
                "model",
                state,
                "C",
                name,
                "",
                src,
                reason,
                text,
                "23–24 dic",
            )
        )
    return out


def z2z6():
    out = []
    top = {3, 5, 6, 7, 8, 9, 11, 12, 16}
    high = {0, 3, 4, 5, 9, 13, 17}
    twin = {14: 1, 17: 4}
    src = [REP + "local-z6ii-rest.md", REP + "local-z6ii-forces.md", "R6650", "R6920-R6927"]
    for i, m in enumerate(load("z6ii_rest_models.json")):
        if i == 3:
            continue
        reason = (
            "Acoplo directo para el top, pero peor que el favorito en fuerzas y pares de más."
            if i in top
            else "No tiene acoplo directo para el top."
        )
        text = f"Fuerzas principales: {group_name(m['group'])}. Partículas de más: {pairs(m['pairs'])}. "
        if i == 16:
            reason = "El mejor de los 18, y cae: la segunda familia pesa demasiado y sus fuerzas piden tres o cuatro masas elegidas."
            text += "Solo en 1 de 66 conjuntos la segunda familia queda por debajo del 5 % de la primera. "
        if i in high:
            text += "Admite supercompañeras a 10¹⁰ GeV, a cambio de elegir muchas masas. "
        if i in twin:
            text += f"Tiene las mismas fuerzas que el contenido {twin[i]}, con otra colocación en los sectores. "
        out.append(
            node(
                f"zz{i}",
                "z2z6ii",
                "model",
                "A",
                "C",
                f"Contenido {i} de Z2 × Z6-II",
                f"{sum(m['pairs'].values())} pares extra",
                src,
                reason,
                text.strip(),
            )
        )
    return out


def lattice_name(roots):
    out = []
    for part in roots.split():
        part = {"?7,126_2": "E7_2", "?7,126_1": "E7_1", "?8,240_2": "E8_2"}.get(part, part)
        kind, level = part.split("_")
        out.append(re.sub(r"\d+", lambda m: m[0].translate(SUB), kind))
    count = Counter(out)
    return " ".join(k + (str(v).translate(SUP) if v > 1 else "") for k, v in count.items())


def z6i_lattices():
    out = []
    audit = load("index_audit.json")
    three = Counter(m["lattice"] for m in audit["three families at (2, 2, 10/3)"])
    scan = audit["scan det 192"]
    for x in load("e6_z6i_class.json")["invariant lattices"]:
        t, name = x["type"], lattice_name(x["roots"])
        classes = f"{x['classes of h']} clases de desplazamiento"
        if x["det"] == 768:
            out.append(
                node(f"l{t}", "z6i768", "class", "X", "C", f"Red {t}: {name}", classes, [REP + "local-index-audit.md", "agents/opus-5.5-high/data/e6_z6i_class.json", "R6187", "R6413"],
                     "Recorrida entera: ninguna lectura con tres familias fuera de SU(5).",
                     f"La red fija del giro tiene vectores cortos de tipo {name}. Se miraron sus {x['classes of h']} clases con las dos maneras de colocar color y fuerza débil. "
                     "Las familias completas salen siempre en número par.")
            )  # fmt: skip
            continue
        n = three[t]
        multi = scan[str(t)].get("different spectra")
        reason = (
            f"Tiene tres familias: {n} espectro{'s' * (n > 1)} con cargas enteras y proporción 5/3."
            if n
            else "Recorrida entera sin tres familias en la proporción 5/3 con cargas enteras."
        )
        out.append(
            node(f"l{t}", "z6i192", "class", "A" if n else "X", "C", f"Red {t}: {name}", classes,
                 [REP + "local-index-audit.md", "agents/opus-5.5-high/data/index_audit.json", "R6410"], reason,
                 f"La red fija del giro tiene vectores cortos de tipo {name}. Con las 22 cargas eléctricas completas se vieron {multi} espectros distintos. "
                 + ("El primer barrido, con 14 cargas, los pasó por alto. Los mejores tienen nodo propio." if n else "Con otras proporciones de hipercarga puede haber tres familias, y esas no sirven tan bien para unir las fuerzas."))
        )  # fmt: skip
    return out


def pretty(roots):
    """'A7^2D5^2' or 'A7 A5 A2^2 A1^3' -> with sub- and superscripts."""
    return re.sub(
        r"\^(\d+)",
        lambda m: m[1].translate(SUP),
        re.sub(r"([ADE])(\d+)", lambda m: m[1] + m[2].translate(SUB), roots),
    )


def census():
    table = {}
    for line in (BASE / "rigid/census/census_table.md").read_text().splitlines():
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) > 11 and c[1].isdigit():
            table.setdefault(c[0], []).append(c)
    src = [
        "notes/rigid-lattice-census.md",
        "agents/opus-5.5-high/rigid/census/census_table.md",
        "R073",
    ]
    known = {"A8^3", "A5^4D4", "D4^6", "E6^4", "A2^12", "A1^24", "E8^3", "D10E7^2"}
    promise = {("A7^2D5^2", "25"), ("A6^4", "2"), ("A5^4D4", "24")}
    out = []
    for name, rows in table.items():
        ident = "k" + re.sub(r"\W", "", name)
        models = sum(int(r[6]) for r in rows if r[6] != "?")
        three = [r for r in rows if int(r[8])]
        total = sum(int(r[8]) for r in three)
        skipped = [r for r in rows if r[6] == "?"]
        state = "R" if total else "A" if skipped else "X"
        if total:
            reason = f"{total} modelos con tres familias, en {len(three)} fondos. Solo unos pocos se estudiaron a fondo."
        elif models:
            reason = "Tiene modelos quirales, ninguno con tres familias en la colocación habitual. Descartado por cálculo a nivel 1."
        else:
            reason = "Ninguna línea de Wilson da un modelo. Descartado por cálculo a nivel 1."
        text = f"Esta red de Niemeier admite {len(rows)} fondos rígidos con el giro 6A. En total dan {models} modelos distintos. "
        text += "Rígido quiere decir que no le quedan radios libres en la mitad izquierda. "
        if skipped:
            text += f"Un fondo, el número {skipped[0][1]}, no se recorrió porque tiene millones de opciones. "
        if name in known:
            text += "Esta red tiene además su propio nodo, con los modelos hechos por otro camino."
        out.append(
            node(
                ident,
                "census",
                "class",
                state,
                "C",
                f"{pretty(name)} en el censo",
                f"{len(rows)} fondos; {models} modelos; {total} con tres familias",
                src,
                reason,
                text.strip(),
                "15–16 dic",
            )
        )
        for r in three:
            star = (name, r[1]) in promise
            clean = int(r[10])
            text = f"Sus fuerzas vienen de los bloques {pretty(r[3].split(' + ')[0])}. "
            text += (
                f"En {clean} de ellos no queda ninguna carga con suma distinta de cero. "
                if clean
                else "En todos hay una carga eléctrica cuya suma no se anula. "
            )
            done = name == "A8^3" or (name, r[1]) == ("A5^4D4", "23")
            text += (
                "Sus modelos se estudiaron más a fondo en otros nodos del mapa."
                if done
                else "No consta en las notas una búsqueda de su vacío; el dato es solo el recuento de familias."
            )
            if star:
                text += " El censo lo señaló como uno de los que más merecía seguir."
            out.append(
                node(f"{ident}_{r[1]}", ident, "class", "R" if star else "A", "C", f"Fondo {r[1]}: {pretty(r[2])}", f"{r[6]} modelos; {r[8]} con tres familias", src,
                     "Señalado como prometedor y no seguido."
                     if star
                     else "Estudiado aparte: sus modelos no llegaron a un mundo correcto."
                     if done
                     else "Tiene tres familias, pero no se siguió con él.", text, "15–16 dic")
            )  # fmt: skip
    return out


# ---- validation ------------------------------------------------------------------------------------------------------


def git_paths(ref):
    done = subprocess.run(
        ["git", "ls-tree", "-r", "--name-only", ref],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    return set(done.stdout.split())


def validate(nodes, links, check_sources):
    problems, warnings = [], []
    ids = Counter(n["id"] for n in nodes)
    problems += [f"id repetido: {i}" for i, c in ids.items() if c > 1]
    parent = {n["id"]: n["parent"] for n in nodes}
    roots = [n["id"] for n in nodes if not n["parent"]]
    if len(roots) != 1:
        problems.append(f"raíces: {roots}")
    registry = tomllib.loads((ROOT / "results/registry.toml").read_text())
    records = registry.get("result") or registry.get("results")
    records = {
        r["id"]: r
        for r in (
            records if isinstance(records, list) else [{"id": k} | v for k, v in records.items()]
        )
    }
    unmerged, refs = {}, {}
    if check_sources:
        listing = subprocess.run(
            ["git", "for-each-ref", "--format=%(refname:short)", "refs/remotes/origin"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        for ref in listing.stdout.split():
            refs[ref] = git_paths(ref)
            for path in refs[ref]:
                unmerged.setdefault(path.rsplit("/", 1)[-1], ref)
    for n in nodes:
        i = n["id"]
        if n["parent"] and n["parent"] not in parent:
            problems.append(f"{i}: padre desconocido {n['parent']}")
        seen, j = set(), i
        while j:
            if j in seen:
                problems.append(f"{i}: ciclo")
                break
            seen.add(j)
            j = parent.get(j)
        if n["state"] not in STATES or n["certainty"] not in CERTAINTY or n["type"] not in TYPES:
            problems.append(f"{i}: códigos {n['state']} {n['certainty']} {n['type']}")
        for field in ("name", "reason", "text", "sources"):
            if not n[field]:
                problems.append(f"{i}: falta {field}")
        visible = " ".join((n["name"], n["reason"], n["text"], n["cases"]))
        for bad in (r"σ\(", r"\bpaper\b", r"opus-5", r"origin/", r"#\d{3}", r"\bPR\b", r"@"):
            if re.search(bad, visible):
                problems.append(f"{i}: texto visible con {bad}")
        files = [s for s in n["sources"] if "/" in s or s.endswith(".md")]
        for s in n["sources"]:
            ident = re.fullmatch(r"R(\d+)(?:-R?(\d+))?", s)
            if ident:
                span = range(int(ident[1]), int(ident[2] or ident[1]) + 1)
                if f"R{ident[1]}" not in records and f"R{ident[1].zfill(3)}" not in records:
                    problems.append(f"{i}: {s} no está en el registro")
                    continue
                evidence = json.dumps(
                    [records.get(f"R{str(k).zfill(3)}", {}) for k in span], ensure_ascii=False
                )
                if files and not any(Path(f.split(": ")[-1]).stem in evidence for f in files):
                    warnings.append(
                        f"{i}: {s} no cita {[Path(f.split(': ')[-1]).name for f in files][:4]}"
                    )
            elif check_sources:
                name = s.split(": ")[-1]
                if s.startswith("origin/"):
                    if name not in refs.get(s.split(":")[0], ()):
                        problems.append(f"{i}: no existe {s}")
                elif s.startswith("informe sin integrar"):
                    if name not in unmerged:
                        problems.append(f"{i}: no existe {s}")
                elif not s.startswith("issue") and not (ROOT / s).exists():
                    problems.append(f"{i}: no existe {s}")
    for a, b, _ in links:
        problems += [f"enlace a {x} desconocido" for x in (a, b) if x not in parent]
    return problems, warnings


# ---- page ------------------------------------------------------------------------------------------------------------


def short(source):
    """Display form of a source: no branch names, only file names and result numbers."""
    if source.startswith("issue"):
        return None
    if source.startswith("informe sin integrar: "):
        return source.split(": ")[1] + " (sin integrar)"
    who = {"origin/dot": "Dot", "origin/model/astra": "Astra", "origin/model/opus-5.5-b": "Opus B"}
    if source.startswith("origin/"):
        ref, path = source.split(": ")
        return f"{path.rsplit('/', 1)[-1]} ({who[ref]})"
    return re.sub(r"^agents/opus-5\.5-high/", "", source)


def page(nodes, links):
    index = {n["id"]: k for k, n in enumerate(nodes)}
    sources = {}
    rows = []
    for n in nodes:
        refs = [sources.setdefault(s, len(sources)) for s in map(short, n["sources"]) if s]
        rows.append(
            [
                index.get(n["parent"], -1),
                "".join((n["state"], n["certainty"])),
                list(TYPES).index(n["type"]),
                n["name"],
                n["reason"],
                n["text"],
                n["cases"],
                n["dates"],
                refs,
            ]
        )
    data = {
        "n": rows, "s": list(sources), "l": [[index[a], index[b], t] for a, b, t in links],
        "states": STATES, "cert": CERTAINTY, "types": list(TYPES.values()),
    }  # fmt: skip
    raw = json.dumps(data, ensure_ascii=False, separators=(",", ":")).encode()
    packer = zlib.compressobj(9, zlib.DEFLATED, -15)
    packed = base64.b64encode(packer.compress(raw) + packer.flush()).decode()
    template = (SRC / "template.html").read_text()
    return template.replace("__DATA__", packed)


def main():
    nodes, links = handwritten()
    nodes += contents() + wide() + z6i_rows() + siblings() + z2z6() + z6i_lattices() + census()
    problems, warnings = validate(nodes, links, "--check-sources" in sys.argv)
    for line in warnings:
        print("aviso:", line)
    for line in problems:
        print("ERROR:", line)
    if problems:
        sys.exit(1)
    counts = Counter(STATES[n["state"]] for n in nodes)
    full = [
        n | {"state": STATES[n["state"]], "certainty": CERTAINTY[n["certainty"]]} for n in nodes
    ]
    text = {
        "date": "2026-12-24",
        "counts": counts,
        "nodes": full,
        "links": [dict(zip(("a", "b", "label"), x, strict=True)) for x in links],
    }
    (DATA / "research_map.json").write_text(json.dumps(text, ensure_ascii=False, indent=1) + "\n")
    print(len(nodes), "nodos", dict(counts), len(links), "enlaces;", len(warnings), "avisos")
    if (SRC / "template.html").exists():
        html = page(nodes, links)
        (ROOT / "progress/mapa-investigacion.html").write_text(html)
        print("html:", len(html), "caracteres")


if __name__ == "__main__":
    main()
