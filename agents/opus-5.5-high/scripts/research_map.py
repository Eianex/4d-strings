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
    "10": ("A", "Apartado: una simetría del espacio interno prohíbe la masa del Higgs y salva al protón, pero ningún quark up tiene masa directa y en los equilibrios probados quedan partículas de más sin masa. Es una búsqueda, no una prueba en contra.",
           "Con 42 campos encendidos todo lo demás puede pesar. De sus seis variantes limpias solo una deja masa a las tres familias de tipo d. En ella un conjunto de 25 campos tiene 14 condiciones para 14 direcciones libres, pero con diez campos por término deja doce partículas de más sin pareja. Sin decidir. Repasadas sus seis variantes limpias, cinco no pueden dar masa a las tres familias de tipo d; la sexta sigue sin decidir tras dos horas de búsqueda. "
           "El 27 de diciembre se hallaron equilibrios con la energía cortada a ocho y a diez campos, que no valen con todos los términos. ", "R7384; R7445; R7446; R8290; R8293"),
    "26": ("O", "Abierto otra vez: fuerzas y top directo pasan con solo paridad de materia. Con su simetría exacta no se halló equilibrio, pero exigirla exacta era una elección nuestra.",
           "Esto último venía de una primera cuenta que miraba solo una parte de las condiciones de equilibrio. ", "R7102; R7601"),
    "30": ("O", "Abierto otra vez: las fuerzas fallan por 0,66 a un lazo, y la cuenta a dos lazos y las correcciones de la cuerda mueven de 0,4 a 0,5.",
           "Estaba descartado por ese fallo. Hay que repetirlo a dos lazos con esas correcciones. ", "R7601"),
    "31": ("R", "En reserva: con su simetría exacta no hay top directo, y sin ella las fuerzas fallan salvo con color ligero. Falta calcular su top con un campo encendido.",
           "El acoplo directo usa partículas que esa simetría deja pesadas. ", "R7098; R7600"),
    "37": ("A", "Apartado: los tres neutrinos quedan sin masa para siempre mientras se conserve la simetría que protege al protón, y no se halla equilibrio.",
           "Un conjunto de 39 campos da masa a los pares extra y a las tres familias, pero no puede estar en equilibrio. La otra variante de la "
           "simetría, con el número de neutrinos correcto, deja tres pares sin masa hasta ocho campos. Las fuerzas fallan por unas 9 unidades. ",
           "R7098; R6976; R6979; R7190-R7196"),
    "40": ("A", "Apartado: con la trialidad bariónica, el equilibrio más simple es imposible y en los vacíos hallados quedan ocho pares sin masa.",
           "Se miró un solo tipo de simetría, así que no es una prueba. Al andar por los vacíos se pierde el top. Con la regla completa conserva uno de sus tres acoplos directos. ", "R7098; R7205; R10060"),
    "47": ("R", "En reserva: ningún conjunto da masa a todo lo que sobra y retrasa la del Higgs, contando términos de hasta ocho campos.",
           "Lo dice un cálculo exacto, con un solo programa: el segundo par Q no gana masa hasta orden 9. A cualquier orden, las cargas permiten todas las masas con el protón a salvo; sus tamaños quedaron sin decidir. Al buscar el mínimo de la "
           "energía, 10 de 10 sorteos acababan con muchos pares extra ligeros. ", "R7103; R7104; R7340; R7341; R10143"),
    "55": ("O", "Pasa los tres filtros a la vez, pero aun con todos los campos encendidos le quedan cuatro pares sin masa. Sin decidir.",
           "Su punto de equilibrio con la trialidad bariónica existe, pero hay que encender dos componentes del mismo campo oculto. "
           "Al exigir las condiciones una a una quedan de 9 a 11 pares sin masa. ", "R7098; R7102"),
    "56": ("O", "Abierto, sin candidato: el vacío donde un equilibrio fijaba el número J no tiene la materia del Modelo Estándar. No se han mirado otros.",
           "Fuerzas y top directo, sí. Protector exacto del protón, no; pide al menos dos masas elegidas. Corregido el 28 de diciembre: lo dimos unas horas como candidato para predecir la fuerza fuerte. ", "R9280; R9281"),
    "65": ("X", "Descartado por cálculo: aun con todos los campos encendidos deja seis pares sin masa, contando términos de hasta seis campos.",
           "Se comprobó en las doce variantes de su simetría. Términos con más campos no se han mirado. ", "R7098; R7204"),
}  # fmt: skip


def contents():
    rows = json.loads((SRC / "inputs/a2cubed_contents.json").read_text())
    own = {"0", "5", "16", "18", "27", "28", "51", "66"}
    src = [
        REP + "a2cubed-filters.md",
        "R7098-R7101",
        REP + "local-hexality.md",
        "R6985",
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
        "ct": ("R", "Sin un top único", "Las fuerzas pueden encajar, pero ningún Higgs da masa directa a una sola familia. En reserva: nadie ha calculado su top con un campo encendido.",
               "El quark top pesa mucho más que los demás, así que se busca un acoplo sin campos encendidos que afecte solo a una familia. "
               "Aquí no existe a ese orden. Podría venir de un término con un campo encendido, que con campos de 0,3 a 0,6 llegaría a valer "
               "entre 0,75 y 1,5. Exigir que sea directo es una suposición nuestra: desde el 25 de diciembre quedan en reserva, no apartados."),
        "cp": ("O", "Fuerzas y top, sin protector del protón", "Pasan las fuerzas y el top; no se conoce una simetría exacta que salve al protón.",
               "Es la misma situación que el contenido 28. El protón dependería de que ciertos términos sean pequeños. Nadie ha buscado su vacío."),
        "c3": ("O", "Pasan los tres filtros", "Fuerzas, top y protón pasan por separado. Cinco de estos siete también los pasaban a la vez; hoy ninguno es candidato.",
               "Con los contenidos 27 y 51, que tienen ficha propia, son siete los que pasan todo junto. Los otros dos, 26 y 31, fallan "
               "al pedir el top y una simetría exacta del protón al mismo tiempo: el 26 vuelve a estar abierto y el 31 queda en reserva. El 65 "
               "ha caído después, el 37 y el 40 están apartados y el 27 y el 47 quedan en reserva."),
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
            refs += [REP + "local-wide-proton.md"] * (key == "37")
            refs += [REP + "local-a2cubed-37.md"] * (key == "37")
            refs += [REP + "local-triality-old.md", REP + "charges-first.md"] * (key == "47")
            refs += [REP + "relations-7.md", REP + "relations-8.md"] * (key == "56")
            refs += [REP + "local-plane-exchange.md"] * (key == "10")
            refs += [REP + "relations-2.md"] * (key == "10")
            refs += [REP + "local-z4r-scan.md", "R7473", "R7474"] * (key == "10")
            refs += [REP + "chosen-review.md"] * (key in ("26", "30", "31"))
            refs += [REP + "a2cubed-filters-91.md"] * (key in ("40", "55", "65"))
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
                "24–27 dic" if key == "10" else "24–28 dic" if key == "56" else "24–29 dic" if key == "47" else "24–25 dic" if key in ("26", "30", "31", "37") else "24 dic",
            )
        )
    for g, (state, name, reason, text) in groups.items():
        out.append(
            node(
                g, "a2cont", "class", state, "C", name, f"{count[g]} contenidos", src, reason, text
            )
        )
    return out


# ---- the 91 contents of the wide search ------------------------------------------------------------------------------

FORCES = ("Sus fuerzas encajan solo si hay partículas de color ligeras, que esa simetría hace inofensivas para el protón; "
          "si todas pesaran más de 10¹⁶ GeV fallarían por {}. ")  # fmt: skip
CEILING = "Aun con todos los campos permitidos encendidos, algo sigue sin masa. Es un cálculo con un solo programa. "
WALK = ["a2cubed-alist-walk.md"]
WIDE = {
    "C14C91A0588D": ("R", "En reserva: con 25 campos hay equilibrio, un Higgs y ninguna partícula de más, pero las fuerzas fallan por 8, y con partículas de más pesadas no bajarían de 1,8. Otro equilibrio reproduce 7 de 13 con 3 números elegidos.",
                     "Con la trialidad bariónica un cálculo exacto dice que no cabe todo hasta orden 10; a cualquier orden las cargas sí lo permiten (29 de diciembre), con masas que serían muy pequeñas. Con B + L − 2Y una fuerza derecha puede "
                     "romperse tarde sin tocar al protón, y el programa encuentra conjuntos posibles hasta grado 8, pero al resolver el equilibrio siempre queda un par "
                     "sin masa. Las fuerzas fallan por 6,3 o más en los vacíos y los neutrinos pesan demasiado. Queda sin andar una variante con 35 campos. "
                     "Revisados con 34 cifras, sus cinco vacíos de grado 7 conservan masas y top, pero dejan una fuerza oculta sin romper: "
                     "una partícula mensajera sin masa de más. "
                     "Corrección del 26 de diciembre: las masas de esos vacíos usaban términos más largos de lo que las ecuaciones justifican. A orden coherente, en 859 equilibrios quedan al menos cuatro pares sin masa; no hay prueba de que tenga que ser así. La fuerza sin romper de 17 de sus 18 puntos antiguos la sienten quarks y leptones, y esos puntos quedan excluidos por experimento; se rompe encendiendo un campo más. La entrada «8 de 13» baja a 7 de 13. Al sortear como pide la fuerza oculta pesa lo mismo que antes, y los neutrinos no cambian. Corregido un signo, con 48 campos encendidos ya no falta ninguna pareja de leptones; eso es un recuento de reglas, sin resolver. "
                     "Aparte, hay un conjunto de 49 campos donde la energía es cero con términos de cualquier longitud, el equilibrio existe para números generales desde siete campos y el Higgs queda ligero sin ajustarlo; le quedan sin masa una pareja de tipo electrón, los down y los leptones. No está resuelto con los números verdaderos. "
                     "Terminadas el 27 de diciembre sus 132 simetrías: el mejor conjunto, de 32 campos, se resuelve con términos de ocho campos y números sorteados desde cinco. Con los números calculados después, ese conjunto cae y ninguno de los 33 de repuesto sirve entero; dos partes de conjuntos dan equilibrios donde pesan más los términos conocidos. "
                     "El 1,8 es una cota sencilla: vale si cada partícula de más pesa entre la centésima parte y una vez la escala de la cuerda, y sin correcciones de la cuerda. Con una pareja mucho más ligera, o con esas correcciones, podría encajar: por eso no está descartado. ",
                     ["charges-first.md", "R10143", "controlled-sets.md", "R8190", "relations.md", "R8240-R8242", "m4-exact.md", "R8140-R8145; R8147", "m1-m4-lists.md", "R8090-R8092", "k-masses.md", "R8153; R8157", "sym-coefficients.md", "R8086", "sign-fix.md", "R8105", "c14c-chosen.md", "R7630-R7639", "generic-count.md", "R8038", "goldstone-review.md", "R8067", "lr-protected.md", "R7240-R7246", *WALK, "R7222-R7224", "R7227", "vacua-recheck.md", "R7532", "local-triality-bounds.md", "R7300", "local-alist-hidden.md", "R7160-R7166"]),
    "9096D4D703C8": ("A", "Apartado: no cabe todo a la vez hasta orden 8, y a orden 10 salen un tau y unos tripletes de color demasiado ligeros.",
                     "Hay dos conjuntos de 33 campos que cumplen lo necesario, con el tau en 5·10⁻⁷ o menos y las fuerzas fuera por 3,4 y 3,8. ",
                     ["local-triality-bounds.md", "R7301-R7306", "local-alist-hidden.md", "R7160-R7166", *WALK, "R7221"]),
    "C4FEBEC13A70": ("A", "Apartado: no pasa la prueba del techo con el Higgs del top ligero, hasta ocho campos.", CEILING, [*WALK, "R7221"]),
    "36ABA3070535": ("R", "En reserva: por cargas caben a la vez el protón a salvo y todas las masas, pero con ocho campos o menos falta una pareja de leptones. Sin decidir.",
                     "Sus fuerzas fallan por 3,7 aun eligiendo tres cantidades. Estuvo apartado por lo que pasa hasta ocho campos; el 29 de diciembre se miró a cualquier orden. "
                     "Una de sus tres opciones falla si los tamaños salen de las cargas. ", ["charges-first.md", "R10143; R10145", "local-alist-hidden.md", "R7162", *WALK, "R7221", "local-wide-proton.md", "R6973"]),
    "EE9FA312E5A0": ("A", "Apartado: no pasa la prueba del techo con el Higgs del top ligero, hasta ocho campos.", CEILING + FORCES.format("0,58"),
                     [*WALK, "R7221", "local-wide-tests.md", "R6891"]),
    "7F5B675CA9CA": ("O", "Abierto: una variante con una fuerza derecha que se rompe tarde pasa la prueba del techo; nadie ha buscado aún su vacío.",
                     "Esa variante deja nueve partículas neutras ligeras de más. En la otra, con los neutrinos justos, no se halló ningún punto en equilibrio: es una "
                     "búsqueda sin éxito, no una prueba. " + FORCES.format("2,51"),
                     ["lr-protected.md", "R7241; R7245", *WALK, "R7220; R7225", "local-tuned-higgs.md", "R7325", "local-wide-tests.md", "R6891", "local-wide-proton.md", "R6975"]),
    "FC476E787E1E": ("O", "Abierto: pasa la prueba del techo solo con siete u ocho campos por término, y nadie ha buscado aún su vacío.",
                     FORCES.format("2,30") + "Es el único contenido guardado con tantas condiciones como incógnitas y todo su grupo oculto roto, pero con la materia ligera que pide las fuerzas quedan muy lejos (estimación). ",
                     ["relations-7.md", "R9130", *WALK, "R7220", "local-wide-tests.md", "R6891"]),
    "1D979620E344": ("A", "Apartado: no pasa la prueba del techo con el Higgs del top ligero, hasta ocho campos.", CEILING + FORCES.format("2,06"),
                     [*WALK, "R7221", "local-wide-tests.md", "R6891", "local-wide-proton.md", "R6973"]),
    "B8CDD4279DA2": ("A", "Apartado, con el motivo por repetir: resuelto el equilibrio hasta grado 8, siempre queda alguna pareja sin masa; pero ese cálculo usó una regla que quitaba términos verdaderos.",
                     "Hay dos familias de vacíos: en una faltan un par Q y un d; en la otra, con 316 puntos, un par L. Revisados con 34 cifras, "
                     "los de la primera aguantan (12 de 16) y de 20 de los 316 no aguanta ninguno: esa cifra no cuenta equilibrios. Sus neutrinos salen entre 170 eV y "
                     "49 GeV, demasiado. Es una búsqueda con un solo programa. Que sus fuerzas encajen no es señal: lo hace el 88 % de unos contenidos inventados. "
                     "Aviso del 25 de diciembre: a sus tablas les faltaban 46 términos de seis campos y 8 de cinco. Hay que rehacerlas y revisar los puntos guardados; "
                     "hasta entonces «siempre queda una pareja sin masa» no es firme, en ningún sentido. ",
                     ["rule-i-audit.md", "R7644", "a2cubed-b8-walk.md", "R7210-R7216", "vacua-recheck.md", "R7534", "local-tuned-higgs.md", "R7322; R7323", "local-triality-bounds.md", "R7307", "local-protected-two.md", "R6990-R6999", "local-b8-hidden.md", "R7130-R7139"]),
    "847A0ABC2637": ("R", "En reserva: con su fuerza derecha a 2·10⁶ GeV esa fuerza se dispara, y sus conjuntos publicados no protegen al protón.",
                     "Con 14 pares extra es el más ligero de los 17. La fuerza derecha se haría intensa cerca de 10⁹ GeV. En esos conjuntos ningún leptón cargado gana "
                     "masa. Tiene simetrías que cuidan del protón, y por cargas dos de ellas admiten todas las masas, pero si los tamaños salen de las cargas no hay solución con las fuerzas. Con esa fuerza a 2·10¹⁰ GeV las fuerzas "
                     "fallan por 0,5 a un lazo y 0,9 a dos. ",
                     ["charges-first.md", "R10143; R10145", "local-lr-check.md", "R7122", "local-light-vector.md", "R6906; R6907", "R6859"]),
    "B565D9970A05": ("O", "Abierto: su equilibrio de grado 10 está certificado por dos programas, pero al sortear bien las masas pierde lo que lo hacía bueno: siete parejas o partículas de más quedan en cero exacto. Hoy no tiene cuenta válida de aciertos; queda otra rama por mirar.",
                     "El top se acopla con 0,79. "
                     "De los cinco vacíos anteriores, revisados con 34 cifras, solo uno era un equilibrio de verdad, y sin top. La regla de la media vuelta no se "
                     "aplica a este modelo. Sus acoplos de tres campos y 520 de los 556 de cuatro son exactos; el resto, sorteado. Quedan 18 de 24 clases sin andar. "
                     "Un solo programa. El grado 9 no estaba obstruido. "
                     "Aviso del 25 de diciembre: todo lo anterior se calculó con una regla que quitaba términos verdaderos (2244 de la energía en la clase 18) y hay que repetirlo. "
                     "Rehecho ya: el equilibrio de grado 10 lo es también de las ecuaciones completas, y de las 35 filas de la criba caen 9, no 10. "
                     "Rehecho el 26 de diciembre con las tablas completas: los dos programas coinciden término a término. Octete y triplete débil reciben masa de los mismos términos. "
                     "Corrección del 27 de diciembre: los dos programas sorteaban masas que rompían la fuerza oculta. Bien hechas, tres parejas d, octeto, triplete débil, la masa del Higgs y otra pareja de dobletes son cero hasta diez campos, y un quark up no pesa. El equilibrio aguanta; las cuentas de aciertos, fuerzas y protón que usaban esas masas se retiran. ",
                     ["sym-coefficients.md", "R8081-R8084; R8089", "goldstone-review.md", "R8066", "b565-redo.md", "R7660-R7669", "exact-higher.md", "R7625-R7628", "local-b565-second.md", "R7700-R7709; R7756-R7765", "rule-i-audit.md", "R7640-R7645", "b565-descent.md", "R7590-R7599", "b565-degree9.md", "R7560-R7569", "chosen-review.md", "R7602-R7604; R7609", "b565-top-rule.md", "R7510-R7516", "vacua-recheck.md", "R7533", "b565-walk.md", "R7250-R7255", "R7208", "local-wide-tests.md", "R6893"]),
    "E16B8B00F3E2": ("A", "Apartado con su simetría de orden 4: protege al Higgs y al protón, pero al equilibrio le sobra una condición. Solo hay equilibrio si se cortan las ecuaciones.",
                     "Las fases de la simetría se han deducido por dos caminos y coinciden. Para cualquier elección de sus 29 campos sobra al menos una condición, "
                     "y el margen es exactamente una: bastaría que un coeficiente real fuera cero para cambiarlo. Calculados los 206 de tres campos, los 523 de cuatro y dos de los cuatro de cinco "
                     "que entran, el margen sigue en una. Solo puede caer por términos de más campos con cuatro o más campos de giro, que aún no se saben calcular. Ninguna fuerza oculta puede condensar aquí con esa simetría. El acoplo directo que le queda daría la misma masa a dos familias. "
                     "El 27 de diciembre se hallaron equilibrios con la energía cortada a doce campos; con términos más largos aparecen nueve ecuaciones más y las fuerzas fallan por 6 o más. No está descartado: un número que valiera cero exacto lo reabriría. ",
                     ["relations-2.md", "R8288; R8289; R8291", "e16b-couplings.md", "R7550-R7556", "twist-phase.md", "R7575; R7577", "local-z4r-e16b.md", "R7440-R7444", "local-plane-exchange.md", "R7384", "hidden-condense.md", "R7268", "R7173"]),
    "BA989B046878": ("A", "Apartado: tiene un vacío limpio, pero los quarks down, up y charm se quedan sin masa hasta siete campos.",
                     "Ese vacío cumple todas las condiciones de equilibrio hasta grado 6 y deja solo el Modelo Estándar y cuatro pares extra ligeros. "
                     "Encender más campos no lo arregla. ", ["R7206; R7207"]),
    "CAE4CEBD2AE1": ("R", "En reserva: los vacíos hallados dejan de 8 a 13 pares sin masa.",
                     "Proteger su Higgs deja sin masa el octete de color. ", ["local-wide-tests.md", "R6894"]),
    "0D0A9B9832EE": ("K", "Candidato por su equilibrio: rehecho con los números verdaderos, llega hasta ocho campos por término sin depender de sorteos. Pero con el freno de una fuerza oculta no tiene sitio: su techo de 1/α es de 14 a 15 y hacen falta de 21 a 26 (estimación). Con nueve se pierde, salvo una igualdad por comprobar. Reproduce de 7 a 9 de 13 con 7 números elegidos.",
                     "La prueba a todo orden no encuentra ningún conjunto de campos en ninguno de los grupos de sus 64 casos con paridad de materia, "
                     "para masas de hasta ocho campos y números genéricos. Un programa. "
                     "Fallan las fuerzas, el tercer quark up y los neutrinos. Aquí octete y triplete débil no comparten sus términos de masa. "
                     "Quedan dos fuerzas ocultas sin romper, que ninguna partícula conocida siente. "
                     "Con paridad de materia exacta la masa del Higgs no puede aparecer antes de seis campos encendidos, y hay un conjunto de 42 campos en que no aparece nunca, a cambio de familias sin masa. "
                     "Un Higgs protegido no deja sin masa al octete, como se dijo: solo si cada campo oculto enciende una componente. Sus programas ya sorteaban como pide la fuerza oculta, así que su cuenta no cambia. No tiene ninguna simetría de orden 3 que proteja al protón. De siete conjuntos de campos guardados, solo el de 19 deja mezclar quarks y pesar a dos neutrinos, y ahí un quark up se queda sin masa. ", ["charges-first.md", "R10142; R10144", "sym-coefficients.md", "local-mu-nogo.md", "R7896", "m2-redo.md", "R8040-R8048", "generic-count.md", "R8032; R8033", "goldstone-review.md", "R8068", "local-parity-ceiling.md", "R7869; R7871-R7873", "local-real-w.md", "R7776; R7779; R7780; R7782", "coefficient-rule.md", "R7973", "local-real-w-second.md", "R7800-R7812", "local-wide2-chosen.md", "R7731; R7737", "local-551d-unify.md", "R7790; R7793", "local-allorders-scan.md", "R7483", "chosen-review.md", "R7600", "local-wide-tests.md", "R6894"]),
    "681DC3917E31": ("R", "En reserva: con partículas de más pesadas, sus fuerzas no bajan de un fallo de 1,7 (límite 0,5). Tiene equilibrio con las ecuaciones cortadas a ocho campos y toda la materia, pero ahí mandan los términos largos; con campos apagados está bajo control y faltan masas.",
                     "Tiene 73 campos que respetan la paridad de materia. Que no quede ninguna dirección libre quiere decir que términos más largos, si son pequeños, mueven el equilibrio pero no lo quitan. "
                     "La masa del Higgs aparece con siete campos encendidos, más tarde que en ningún otro contenido medido hasta ahí. Los números de tres y cuatro campos son los verdaderos; el resto, sorteados. No se han calculado protón ni neutrinos. La cuenta de las fuerzas es sencilla: supone que cada partícula de más pesa entre la centésima parte y una vez la escala de la cuerda, y no incluye las correcciones de la cuerda. No es una prueba en contra. ", ["controlled-sets.md", "R8190", "m12-higher.md", "R8130-R8139", "sign-fix.md", "R8106-R8109", "local-parity-ceiling.md", "R7870"]),
    "1DA63C5D8ADB": ("R", "En reserva: no puede conservar una paridad de materia exacta con las cargas en equilibrio (32 de 32 casos, con certificado). Sin exigirla exacta no se ha mirado.",
                     "Su equilibrio de cargas existe si se encienden varias componentes del mismo campo oculto, pero rompe la paridad. ", ["local-parity-ceiling.md", "R7867", "chosen-review.md", "R7600", "local-wide-check-all.md", "R7172"]),
    "551D40AD725A": ("R", "En reserva con el freno que tenemos, no descartada. En doce puntos conserva entera su fuerza oculta SU(3), que puede frenar el dilatón, pero se apartan: el quark bottom no queda en la pareja del top. Otras dos paridades se cierran, la 76 por dos signos del equilibrio y la 72 por las cargas; la 2 queda sin mirar a fondo. Tienen su ficha. En sus dos puntos antiguos, P1 y P2, esa fuerza estaba rota. Lo que sigue es de esos puntos antiguos. Antes era la candidata de referencia: con un Higgs ajustado a mano tiene un punto con masa para todas las familias, mezcla, tres neutrinos ligeros y justo nuestras 12 fuerzas. El equilibrio aguanta hasta nueve campos, con números en parte sorteados, y con diez ese punto cae según un cálculo numérico. Quedan 11 direcciones que ninguna ecuación fija. Apagar uno de los diez campos no lo arregla todo: en un caso el electrón queda sin masa, en otro las fuerzas no se juntan, y en el que protege el equilibrio para siempre cuatro quarks quedan sin masa; ese pasa a reserva. Las masas descansan en 249 productos sin calcular. No acierta ningún número medido. En ese punto las tres fuerzas fallan por 2,0 a 2,3 cuando se admite 0,5; en otros dos, elegidos para ello y resueltos hasta ocho campos, se juntan solo con un factor 3 de margen. Lo que falla en todos ellos: el protón pide supercompañeras de más de mil millones de GeV y el Higgs, de menos de 150 millones. Con un campo más, el 104, las tres cosas caben a la vez, si los dos Higgs se reparten el trabajo casi a medias, en un punto elegido a mano y resuelto hasta ocho campos, según dos programas de la misma línea. Pero en esos puntos el quark top sale demasiado ligero, 25 y 124 GeV contra 172,6: hoy no tiene ningún punto con todo a la vez. De 514 conjuntos de campos, solo uno, el 283, deja sitio, y está sin resolver. No es todavía un vacío: con diez, once y doce campos quedan empujones sin resolver. Gira los dos lados de la cuerda, cada fuerza entra dos veces y todas sus cargas son enteras. En los 80 conjuntos con el Higgs ligero por simetría no salen juntos dos neutrinos con masa, mezcla de quarks y tres familias; ni en su equilibrio de 35 valores, donde up, down, electrón y muon quedan a cero. Un plano puede abrirse.",
                     "Dos hermanas, M61 y M62, estuvieron delante unas horas, y sus puntos no son equilibrios: caen con cinco y con siete campos. Los otros dos puntos de M1 aguantan los ocho campos resueltos. Va delante de M56 por tres cosas: solo 12 fuerzas, cargas enteras y mejores fuerzas; pero M56 no ha pasado por la misma búsqueda. Había dejado de ser candidato el 29 de diciembre, por una cuenta de cargas que solo vale con el Higgs ligero por simetría. Fuerzas y protón juntos fallan en 8 casos de 8. Otro equilibrio, con los números verdaderos hasta cinco campos, reproduce 11 de 13 con 5 elegidos en el 5 o el 15 % de los sorteos. "
                     "Al principio se apartó porque ninguna fuerza oculta suya explica la rotura de la supersimetría; eso es una suposición nuestra, no un fallo medido. Era el mejor caso para romper la supersimetría con una fuerza oculta. Con campos pequeños la constante que haría falta es exactamente cero y "
                     "siempre queda algún par sin masa; cuando no es cero, los campos valen más que la escala de la cuerda. No es una imposibilidad: dos de sus seis "
                     "clases están sin andar. Su vacío de grado 6 era de unas ecuaciones con todos los números sorteados; el que cuenta ahora es de grado 7, con los números verdaderos de tres y cuatro campos. Una simetría exacta con una pareja de quarks ligera prohíbe en él "
                     "la masa del Higgs, pero esa misma simetría anula la constante. "
                     "Corrección del 26 de diciembre: de los diez números de cinco campos, calculados por primera vez, uno sale cero dentro del error, y con él una condición de equilibrio se queda con un solo término. Sin sortear nada se sabe que 76 de 1045 números son cero exactos, que solo sobrevive la paridad de materia, que las jerarquías de masas salen de la estructura y que el octete y el triplete débil reciben masa de los mismos 106 términos, por lo que esa rama no une las fuerzas sin elegir dos masas. No hay ninguna obstrucción exacta del modelo. La subida a grado 10, con ecuaciones sorteadas, da 6 de 13. "
                     "Rehecho el 26 de diciembre: el punto antiguo no es un equilibrio. El nuevo tiene 34 campos encendidos y deja sin romper una fuerza oculta que ninguna partícula conocida siente; con ella quedan cuatro neutrinos pesados sin masa a todo orden (pregunta abierta, no defecto). El electrón no tiene masa a este orden. Octete y triplete débil llevan el mismo número delante de su masa, así que pesan igual. A grado 8 hay un equilibrio certificado cercano (8 de 13); a grado 9 no se ha encontrado. Sus cargas vienen de dos parejas de planos intercambiados; sus cuatro dimensiones se eligen, no se derivan. "
                     "Hasta grado 7 las condiciones no se contradicen: un punto las pasa casi todas, pero solo con los números para los que se buscó. Una búsqueda con todo en el objetivo dio 32 equilibrios certificados y ninguno lo cumple todo. La masa del Higgs y la unión de las fuerzas tiran en sentidos contrarios, sin que sea una prohibición. No existe en él un equilibrio que se anule término a término a todo orden con todas las parejas pesadas (búsqueda completa con código). "
                     "Otros equilibrios suyos no llevan ninguna masa a mano: uno une las fuerzas (8 de 13 con 3 elegidos) y otro acierta 9 o 10 con 3. El neutrino falla en todos. "
                     "No está demostrado si sus planos internos pueden crecer, como los de T3. La dirección pendiente no es el tamaño de un plano corriente y no lleva a ocho ni a diez dimensiones; contra seis solo hay un argumento físico. "
                     "Subió a candidato el 27 de diciembre por un equilibrio resuelto y materia sin nada de más en el mismo punto: un conjunto de 35 campos donde los términos largos pesan poco. Con el Higgs ligero por simetría nunca da masa a las tres familias; ajustándolo a mano, sí. Desde el 31 de diciembre se sabe que ninguna simetría puede protegerlo: si pesan los quarks d, los leptones cargados y los octetos, la misma suma de cargas permite su masa. ",
                     ["core-best.md", "R14800-R14805", "core-protonmix.md", "R13880-R13889", "core-kills.md", "R13940-R13951", "core-recheck.md", "R13925", "core-rulepoint.md", "R13811", "core-rules23.md", "R13861-R13864", "core-dpair.md", "R13760-R13762", "core-m1sheet.md", "R13660-R13669", "core-m1ten.md", "R13620-R13629", "core-generic.md", "R13501", "core-m1vac.md", "R13200-R13207", "core-m1both.md", "R13260-R13271", "core-m1scale.md", "R13280-R13289", "core-lists.md", "R13100-R13107", "core-review1.md", "R13040-R13052", "core-steps1.md", "R13160-R13169", "core-m1law.md", "R13120-R13129", "core-fair1.md", "R12900-R12911", "core-forces1.md", "R12820-R12830", "core-honest.md", "R12863; R12864; R12867", "core-m1open.md", "R12920-R12929", "core-levels.md", "R12429; R12430", "core-side.md", "R12387", "core-left.md", "R10840", "m1-joint.md", "R10160-R10168", "m1-exact.md", "R8170-R8179", "origin-7.md", "R8503-R8505", "origin-6.md", "R8489", "m4-exact.md", "R8146", "m1-m4-lists.md", "R8093-R8097", "k-masses.md", "R8153; R8154; R8157", "sym-coefficients.md", "R8085; R8087", "goldstone-review.md", "R8063-R8065", "generic-count.md", "R8031", "551d-joint.md", "R7930-R7937", "551d-real.md", "R7680-R7689", "local-551d-levers.md", "R7820-R7837", "551d-rsym.md", "R7900-R7906", "551d-origin.md", "R7690-R7695", "551d-structure.md", "R7670-R7678", "551d-climb.md", "R7650-R7659", "local-551d-unify.md", "R7766-R7775; R7790-R7798", "local-551d-thresholds.md", "R7746-R7753", "551d-chosen.md", "R7610-R7619", "local-551d-second.md", "R7710-R7719; R7740-R7745", "chosen-review.md", "R7601; R7604", "551d-su3.md", "R7520-R7527", "hidden-condense.md", "R7263; R7266", "local-light-pairs.md", "R7425; R7426", "local-tuned-higgs.md", "R7326",
                      "local-wide-tests.md", "R6892; R6895-R6897"]),
    "2AD64AE1B09D": ("R", "En reserva: puede proteger al Higgs y dar masa a todos los pares, pero no a las tres familias: como mucho a dos quarks up, dos down y un leptón.",
                     "Corrección del 27 de diciembre: decíamos que con el Higgs protegido no cabía el equilibrio; era un signo. Un conjunto de 32 campos no tiene ninguna ecuación imposible hasta seis campos. No está resuelto. La simetría que cuida de su protón es de un tipo que se rompe al romperse la supersimetría. ", ["build-crack.md", "R17812; R17813", "old-checks.md", "R8182", "local-wide-proton.md", "R6974; R6977"]),
    "ADE85C047396": ("R", "En reserva: con la simetría exacta del protón, las simetrías que conserva separan una familia de leptones y queda algún par sin masa; sin exigirla exacta no se ha mirado. Con otra torsión es M10.",
                     "", ["chosen-review.md", "R7600", "local-protected-two.md", "R6991", "local-wide-proton.md", "R6973"]),
    "68A6F7787814": ("R", "En reserva: si se conserva exacta la simetría del protón, quedan pares extra sin masa hasta seis campos; sin ella no se ha mirado.", "", ["chosen-review.md", "R7600", "local-wide-proton.md", "R6973"]),
    "4EB7EC91AF36": ("R", "En reserva: si se conserva exacta la simetría del protón, queda al menos un par d sin masa hasta seis campos; sin ella no se ha mirado.", "", ["chosen-review.md", "R7600", "local-wide-proton.md", "R6973"]),
    "116F192282FE": ("O", "Solo encaja las fuerzas con un bosón de fuerza ligero; una búsqueda corta no ha dado un conjunto completo.", "",
                     ["local-light-vector.md"]),
    "C1440B41A0A5": ("O", "Abierto: su paridad de materia no se había visto por un error de orientación. Repetidos sus filtros, la tiene junto con el top directo, pero con ella las fuerzas no encajan.", "", ["local-other-torsions.md", "R7844"]),
    "DEE022226ED3": ("O", "Abierto otra vez: pedía cinco masas elegidas con vacíos de hasta cuatro campos por masa. Ese límite era nuestro, y con ocho campos la cota baja a una.", "", ["chosen-review.md", "R7601"]),
    "B5D572C08D8E": ("A", "Apartado por una cuenta, no por una prueba: con todos los campos permitidos encendidos tiene dos ecuaciones más que incógnitas.",
                     "Dos de sus cinco parejas de quarks d pueden romper el protón. Con masas libres las fuerzas encajan aunque esas dos pesen una centésima de la escala de la "
                     "cuerda, pero no se conoce ningún equilibrio. La búsqueda con campos apagados se paró sin decidir: si aparece uno, vuelve. ",
                     ["m16.md", "R8642", "m15-physics.md", "R8621; R8627", "local-wide-tests.md"]),
    "3D9BBDB6B447": ("R", "En reserva, como laboratorio: tres familias, un Higgs protegido y un punto que cumple todas las ecuaciones con la serie bajo control, pero con 166 de los productos que mandan sorteados y las fuerzas mal por unas 4 unidades. En tamaños, fuerzas y equilibrio caben juntos.",
                     "Con el Higgs protegido, una pareja de quarks dobles de más queda ligera y se desintegra enseguida: por ahí no cae. Cinco de sus seis parejas pesadas de quarks d "
                     "sirven de puente para romper el protón, pero solo dos llegan casi sin freno a la materia ligera, y con un acoplo grande. Corrección del 28 de diciembre: "
                     "deja de ser candidato. Los puntos anteriores eran equilibrios de una energía cortada y con números sorteados. Con los calculados después, cinco de ellos no cumplen las ecuaciones; y cortando a nueve campos o menos no puede haber ninguno fiable. "
                     "Otros dos, B y D, juntaban las fuerzas con el protón justo en el límite; con los números calculados caen también. La masa de las supercompañeras está elegida. Si fuera de unos 10⁹ GeV, su quark bottom tendría que ser mucho más ligero de lo que da la elección más directa. Sus puntos cumplen dos límites que no dependen del equilibrio, pero de ellos no sale una predicción de la fuerza fuerte. ",
                     ["relations-3.md", "R8449-R8451", "m15-physics.md", "R8622; R8624; R8629; R8630; R8632", "d-couplings.md", "R8687", "m16.md", "R8647", "relations-4.md", "R8600; R8607; R8608", "high-scale.md", "R8751", "m15-window.md", "R8703; R8706; R8712", "m15-exact.md", "R8801; R8804; R8805; R8809", "m15-balance.md", "R9102; R9103", "relations-11.md", "R9649; R9650"]),
    "D6119D648693": ("O", "Puede bastar con una masa elegida; un veredicto anterior en contra se retiró al corregir la unidad de masas.", "", ["local-wide-tests.md"]),
}  # fmt: skip


def touched(refs):
    """True if a wide content cites a report integrated on 25 December."""
    new = ("alist-walk", "triality-bounds", "alist-hidden", "b8-walk", "lr-check", "light-vector",
           "plane-exchange", "b565-walk", "lr-protected", "tuned-higgs", "b565-top-rule", "z4r-e16b", "551d-su3",
           "vacua-recheck", "b565-degree9", "e16b-couplings", "chosen-review")  # fmt: skip
    return any(r.endswith(f"{name}.md") for r in refs for name in new)


def without_top():
    """Wide contents left without a cubic H_u of rank 1 by right-momentum conservation."""
    rule = "coupled H_u [sector, rank, entries], all rules"
    return {c["key"]: bool(c[rule]) for c in load("wide_check_all.json")["contents"]
            if c["list"] == "a2cubed_wide.json" and not any(h[1] == 1 for h in c[rule])}  # fmt: skip


def wide():
    out, lost, table = [], without_top(), load("a2cubed_filters_all.json")
    for m in load("a2cubed_wide.json")["models"]:
        if not all(m["passes [P<=18, F3, F4, F5]"]):
            continue
        key, is_open = m["key"], m["force rule leaves it open"]
        src = [REP + "local-a2cubed-wide.md", "R6665", REP + "a2cubed-filters-91.md", "R7200"]
        state = "O" if is_open else "A"
        reason = (
            "La regla de las fuerzas no lo cierra. Por estudiar."
            if is_open
            else "La regla de las fuerzas lo cierra salvo que haya partículas de color o un bosón de fuerza ligeros."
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
        text += f"Es el número {m['rank']} de la lista. Un segundo programa confirma su espectro. "
        parity = [
            z
            for s, z in table[key]["symmetries"].get("matter parity", {}).items()
            if s.startswith("D = 0") and ", top" in s
        ]
        if parity:
            text += (
                "En equilibrio puede conservar la paridad de materia y el top directo a la vez. "
            )
        if key in WIDE:
            state, reason, extra, refs = WIDE[key]
            text += extra
            for r in refs:
                src += [REP + r] if r.endswith(".md") and ":" not in r else r.split("; ")
        elif key in lost:
            state = "R"
            reason = "En reserva: al exigir una regla que faltaba, ningún acoplo directo da masa a una sola familia; su top con un campo encendido no se ha calculado."
            text += (
                "Le queda un acoplo que daría la misma masa a dos familias. "
                if lost[key]
                else "No le queda ningún acoplo directo del top. "
            )
            src += [REP + "local-wide-check-all.md", "R7173"]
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
                "24–30 dic"
                if key in WIDE and "core-review1.md" in refs
                else "24–29 dic"
                if key in WIDE and {"charges-first.md", "core-left.md"} & set(refs)
                else "24–27 dic"
                if key in WIDE and {"sym-coefficients.md", "sign-fix.md", "old-checks.md", "relations-2.md"} & set(refs)
                else "24–26 dic"
                if key in WIDE and "local-parity-ceiling.md" in refs
                else "24–25 dic"
                if key in WIDE and touched(refs)
                else "24 dic",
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
            "Acoplo directo para el top, pero peor que el contenido 28 en fuerzas y pares de más."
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


LABELS = {"551D40AD725A": "M1", "0D0A9B9832EE": "M2", "B565D9970A05": "M3", "C14C91A0588D": "M4", "E62FC0CF2572": "M5",
          "E16B8B00F3E2": "M6", "0EF54B38C4FD": "M7", "5FFD60EB0115": "M11", "681DC3917E31": "M12",
          "40658D881442": "M14", "3D9BBDB6B447": "M15", "B5D572C08D8E": "M16",
          "774B35277CC6": "M18", "1AC4FB002B50": "M19",
          "7FC8358B7819": "M61", "8F71D8187AE6": "M62", "58BFA92ACD0F": "M63"}  # fmt: skip


def relabel(nodes, links):
    """Short names (M1 to M7, M11, M12, M14 to M16, M18, M19, M61 to M63) instead of the codes; each model keeps its code in its own card.
    M17 is written by hand: its code is the beginning of that of M9. M20 (A5^4 D4 b 14), M21 (A5^4 D4 a 16),
    M22 (3,23,23,3,3), M23 (23,23,23,3,18) and M25 (A5^4 D4 c 45) have no code; M24 is not used: it is the Mathieu group."""
    own = {f"x{key[:6]}": key for key in LABELS}

    def clean(text):
        for key, name in LABELS.items():
            text = re.sub(f"{key[:6]}[0-9A-F]*", name, text)
        return text

    for n in nodes:
        for field in ("name", "cases", "reason", "text"):
            n[field] = clean(n[field])
        if n["id"] in own:
            n["text"] = f"Código {own[n['id']]}. {n['text']}"
    return nodes, [[a, b, clean(t)] for a, b, t in links]


def main():
    nodes, links = handwritten()
    nodes += contents() + wide() + z6i_rows() + siblings() + z2z6() + z6i_lattices() + census()
    nodes, links = relabel(nodes, links)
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
        "date": "2026-12-31",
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
