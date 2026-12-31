**Qué se construye:** la cuerda (29, 90, 254, 0, 445) con su fuerza de leptones entera arriba y rota abajo, cerca de la escala m de las compañeras.
**Qué cambia:** la fuerza de leptones pasa sus dos pruebas, con una elección pequeña. La cuerda no lleva la etiqueta M74 por otra razón: con un solo tamaño de valores, sus tres fuerzas no se juntan. *El acierto de 0,01 a 4 · 10¹⁰ GeV deja de contar.*
**Nuevo y comprobación, elegido:** nuevo, cómo ganan masa las partículas sueltas de carga 1/2 y el recuento por parejas. Conocido, que un sneutrino derecho puede romper una fuerza así (arXiv:1010.3968, resumen abierto). Elegidos, el valor v, el tamaño x y los acoplos pequeños.

> **Continuación del 31 de diciembre de 2026 (build-twosizes, integración 116).** (29,90,254,0,445) queda *apartada*: tampoco con dos tamaños de valores hay un conjunto que junte sus fuerzas a menos de 0,5 (búsqueda completa, R18082). Los números de campos de este informe no llevan la regla del momento derecho y son mínimos.

# 1. Una página para leer

**Paso 1. La idea.** La cuerda trae una fuerza que cuenta leptones. En vez de quitarla, la dejo entera hasta abajo. Se rompe cuando un campo neutro de carga leptónica 1 toma un valor v.

**Paso 2. ¿Hay sitio para v?** Sí, a mano. Por debajo de 10⁸ GeV las partículas de media carga serían demasiado ligeras. Por encima de unos 2 · 10⁹ GeV el protón pide un acoplo pequeño. Los gauginos no ponen condición: se desintegran en tres quarks. (`heuristic`)

**Paso 3. Las partículas sueltas de carga 1/2.** No matan a la cuerda. Cada pareja suelta recibe masa con tres valores de v:

- masa ≈ v³ ÷ (masa de sus vecinas)²

Con v y vecinas en 4 · 10¹⁰ GeV sale 4 · 10¹⁰ GeV. Pero hace falta una pareja de campos, uno de carga 1 y otro de carga −1. *El sneutrino derecho solo no basta:* deja sin masa los dos dobletes. (`numerical`, por cargas)

**Paso 4. Lo que falla.** El encuentro de las fuerzas suponía dos cosas a la vez. Los ocho tripletes de hipercarga 1/6 y los cinco pares de dobletes pesan m. Las 44 parejas de carga 1/2 pesan mucho más. Una masa hecha con n campos de tamaño x vale M · xⁿ. He contado n:

| Parejas de más | Cuántas | Con 1 campo | Con 2 | Con 3 o más |
|---|---|---|---|---|
| tripletes de carga 1/6, deben ser ligeros | 8 | 1 | 6 | 1 |
| dobletes sin hipercarga, deben ser ligeros | 5 | 0 | 2 | 3 |
| carga 1/2, deben ser pesadas | 44 | 12 (dos, sin ningún campo) | 17 | 15 |
| d | 2 | 0 | 2 | 0 |

*Las que deben ser ligeras y las que deben ser pesadas piden lo mismo: dos campos.* Ningún x las separa. Es lo que le pasó a M72.

**Paso 5. Cuánto falla.** A 4 · 10¹⁰ GeV, con el mejor x, 0,04, las fuerzas fallan por 10,5 unidades de 1/α. El margen es 0,5. Con todos los neutros puestos falla por 8,9. Si m se mueve, el mejor caso es 7,6 a 8,1, con m en el borde bajo que miré, 10⁸ GeV.

**Paso 6. ¿Protege la fuerza de leptones a las ligeras?** No. Los tripletes llevan cargas 1/2 y −1/2, y se emparejan entre ellos. Las de carga 1/2 llevan las mismas.

**Paso 7. Lo que sí ayuda.** Otra fuerza de más, también entera hasta abajo, puede prohibir unas masas y permitir otras. Encontré una que deja ligeros siete tripletes, tres pares de dobletes sin hipercarga y solo tres parejas de carga 1/2. El fallo baja de 8,9 a unos 3. *Las partículas serían ligeras porque su fuerza se rompe tarde, y no por un x pequeño.* No llega a 0,5, y esa fuerza no conserva los leptones. Con la de leptones más otra, el fallo es 3,9.

**Decisión.** La fuerza de leptones se conserva como pieza buena. Esta cuerda queda aparcada por las fuerzas, sin etiqueta. No está excluida.

# 2. A mano: la ventana de v

Letras: v es el valor que rompe la fuerza. M = 5 · 10¹⁷ GeV es la cuerda. m = 4 · 10¹⁰ GeV son las compañeras. Todo `heuristic`, con acoplos de orden uno donde no se diga.

| Prueba | Qué pide | v en GeV |
|---|---|---|
| Fuerza nueva no vista en LEP | escala por encima de decenas de TeV (de memoria; arXiv:1811.04320, resumen abierto, dice que LEP es lo más estricto si toca al electrón) | más de unos 10⁵ |
| Partículas de carga 1/2 pesadas (más de 640 GeV en CMS para carga 2/3, arXiv:2402.09932, resumen abierto; pongo 1000) | v³ ÷ m² mayor que 1000 GeV, si sus vecinas pesan m | más de unos 10⁸ |
| Gauginos fuera a tiempo | nada: se desintegran por u d d, que ya está permitido | libre |
| Protón, por el término directo v ÷ M | con u d d de 0,04: v ÷ M menor que 4 · 10⁻⁹ | menos de unos 2 · 10⁹ |
| Protón, por mezcla de L con el Higgs | ver abajo | acoplo elegido |
| Neutrinos | ver abajo | cerca de m, o acoplos pequeños |

**Protón.** La cota es de memoria: producto de Q L d por u d d menor que 1,6 · 10⁻¹⁰ con compañeras de 4 · 10¹⁰ GeV. Solo cuenta para los quarks ligeros. Con v = m el término directo vale 8 · 10⁻⁸ y pide un u d d de los quarks ligeros menor que 2 · 10⁻³. *Es del tamaño de las masas de los quarks ligeros.* La mezcla de L con el Higgs añade otro Q L d: el acoplo de masa del quark extraño por el ángulo de mezcla. Con un ángulo de 0,01 da unos 5 · 10⁻⁷ y pide u d d menor que 3 · 10⁻⁴.

**Neutrinos.** Los neutros llevan solo 1 o −1.

- Un neutrino derecho se junta con la compañera de la fuerza nueva y pesa cerca de m. Da al neutrino corriente y² · 3 · 10⁴ ÷ m GeV. *Con y = 0,008 salen 0,05 eV.*
- Los otros dos reciben masa con dos valores, v² ÷ M. Con v = m son unos 3000 GeV. Con v = 10⁸ son 20 MeV. Para no pasar de 0,05 eV piden acoplos menores que unos 2 · 10⁻⁶ y 10⁻⁸.

**Qué empuja a v fuera de cero.** El freno da una masa m parecida a todos los escalares. Con un signo negativo para el sneutrino, su propia fuerza lo para en v ≈ m ÷ g, unos 10¹¹ GeV. *El signo no lo sé.* Una pareja de carga 1 y −1 no tiene ese freno y puede llegar más lejos.

**Hace falta una pareja.** (`symbolic`) Los dos dobletes sueltos llevan −3/2 cada uno. Su masa pide valores de carga total 3, luego de campos de carga 1. Los singletes sueltos piden carga −1. El sneutrino solo da una de las dos. *Tienen que tomar valor un campo de cada signo.*

**Respuesta de la mano.** Hay ventana: de 10⁸ a 2 · 10⁹ GeV sin pedir nada raro a u d d, siempre que la mezcla de L con el Higgs sea pequeña, y hasta m si u d d de los quarks ligeros es menor que unos 3 · 10⁻⁴. *En los dos casos hay un número pequeño elegido.*

# 3. Las parejas sueltas

Programa: [build_lepton.py](../scripts/build_lepton.py); salida: [build_lepton.txt](../data/build_lepton.txt). Cuenta mínima de campos de carga ±1, con los de carga 0 libres. (`numerical`, solo cargas)

| Campos puestos | Valores para todos los dobletes | Dobletes sin masa | Valores para los singletes de carga 1/2 | Singletes sin masa |
|---|---|---|---|---|
| los dos signos | 3 | 0 | 6 | 0 |
| solo −1, el sneutrino derecho | 0 | 2 | 6 | 0 |
| solo 1 | 3 | 0 | 0 | 2 parejas |

- Los tres son la carga que falta: 2 · 3/2. *No se puede hacer con menos.*
- Si las vecinas pesan M, la suelta pesa v³ ÷ M²: con v = 4 · 10¹⁰ GeV, 0,3 MeV. **Eso sí estaría excluido.** Las vecinas tienen que ser ligeras.
- Con compañeras rotas puede haber masas sin la pareja, de otra potencia. No las calculé.

# 4. Las fuerzas con una U(1) más

- *La fuerza de leptones no mueve el encuentro a un lazo* (`symbolic`). La inversa del cuadrado del acoplo de la hipercarga es la longitud de Y en una matriz que corre en línea recta. Romper L por abajo deja Y entera y la misma suma. No importa que L y Y no sean perpendiculares (producto −0,5). Solo cuentan los campos que siguen ligeros.
- *Un solo tamaño x* (`numerical`, freno `heuristic`):

| Campos puestos | Fallo a 4 · 10¹⁰ | x | Mejor fallo, m de 10⁸ a 10¹² | Con un factor 3 libre en cada masa | Con un factor 10 |
|---|---|---|---|---|---|
| fuerza de leptones entera | 10,5 | 0,04 | 8,1 | 6,4 | 4,7 |
| todos los neutros | 8,9 | 0,02 | 7,6 | 5,7 | 4,4 |

- *Dos tamaños*, uno para tripletes y dobletes sin hipercarga y otro para el resto: 1,6 con 0,0006 a 0,002 y 0,8. Tampoco llega, y serían dos números elegidos.
- *Una fuerza que proteja* (`numerical`, búsqueda al azar con mejora, no completa). Lo protegido pesa m y todo lo demás M, que es lo más favorable:

| Fuerzas enteras hasta abajo | Mejor fallo | Ligeros: d, tripletes, dobletes 0, dobletes H, carga 1/2 |
|---|---|---|
| una cualquiera | 2,7 | 2, 5, 4, 3, 1 |
| dos cualesquiera | 3,0 | 0, 6, 3, 3, 2 |
| la de leptones y otra | 3,9 | 0, 5, 3, 2, 3 |
| la de leptones y dos más | 4,3 | 0, 6, 3, 2, 6 |

En casi todas, D = 0 no deja puestos todos los campos que supongo. *Son cotas optimistas.* Los d de más protegidos piden además que la masa de las familias siga permitida, y no lo miré.

**M72, en dos líneas.** build-m72 ya la ha aparcado por el mismo choque, con 43 parejas de carga 1/2. Su fuerza guardada es quarks menos leptones. No repetí la cuenta de sus dobletes sueltos.

Paré ahí. No resolví D = F = 0.

# 5. Límites

- El número de campos usa las cargas y el momento derecho entero. Es un mínimo: la cuenta real puede ser mayor.
- Freno con un factor 5 de error. Un lazo. Un solo x para todos los campos.
- Las búsquedas de fuerzas que protegen tuvieron 90 a 100 segundos. No son listas completas. El primer bloque se cortó por tiempo.
- Cotas de LEP y del protón, de memoria. La de CMS es para cargas 2/3 y 1/3, no para 1/2.
- El signo de la masa del sneutrino no está calculado.
- Sin lector. `ruff` pasa. Sin pytest, Lean ni CI.

**Corrige a build-pure53:** el encuentro de 0,01 a 4 · 10¹⁰ GeV (R18050) dejaba libre la masa de cada pareja. *Era una condición necesaria, no un acierto.*

# 6. Títulos propuestos para el registro

| ID | Título | Estado |
|---|---|---|
| R18056 | String (29,90,254,0,445): its lepton number, broken by values v of charge 1 and −1, lets every chiral pair of charge 1/2 gain mass with three values; the right-handed sneutrino alone leaves two doublets massless | numerical |
| R18057 | The same string has a window of v, from 1e8 GeV to the superpartner scale 4e10 GeV, for the proton, the charge-1/2 particles, the gauginos and the neutrinos, with small couplings chosen | heuristic |
| R18058 | The same string: the eight triplets of charge 1/6 and most of the 44 pairs of charge 1/2 get mass with the same number of neutral fields (two), so with one size of the values the three forces miss by 8.9 to 10.5 in 1/alpha at 4e10 GeV and by at least 7.6 from 1e8 to 1e12 GeV | numerical |
| R18059 | A U(1) that commutes with hypercharge and breaks at a low scale does not change the one-loop meeting of the forces except through the fields it keeps light | symbolic |
| R18080 | The same string: one more U(1) kept whole down to the superpartner scale can keep most triplets light and most charge-1/2 pairs heavy; the best miss found is 2.7, and 3.9 with the lepton number also whole | numerical |

R18081 a R18089 quedan sin usar. R18050 necesita la nota de arriba.

# 7. Siguiente paso exacto

Poner esta cuenta por delante de todo, antes de mirar familias o protón. En las cuerdas con SO(8) puro y un top:

1. Contar las parejas de carga 1/2 y los campos que pide cada una.
2. Contar lo mismo para las parejas que las fuerzas quieren ligeras.
3. Quedarse solo con las cuerdas donde lo ligero pide al menos dos campos más que lo pesado, o donde una fuerza de más separa los dos grupos. *Tarda segundos por cuerda.*

# 8. Mapa

sitio 1 → cuerda sin anomalía con fuerza de leptones → ventana de v: sí → media carga suelta: gana masa con tres valores → un solo tamaño x: **no junta las fuerzas** → buscar cuerdas donde lo ligero y lo pesado se separen por número de campos o por una fuerza de más.
