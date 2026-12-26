# 551D40AD725A, carácter 39: soportes con simetría R exacta (ceros de F a todo orden)

> **Nota de integración (26 de diciembre de 2026).** Los N sin masa a grado 7 son siete en A2 y seis más uno ligerísimo en «28» (R8063, `goldstone-review.md`). Las demás masas sorteadas son provisionales.

Tarea `551d-rsym`, `opus-5.5-high` (Opus 5.6; los criterios y la primera mitad, Fable 5.2), 26 de diciembre de 2026.
IDs propuestos R7900 a R7909 (solo propuestas). Sin PR. Los criterios del final se subieron antes de calcular (6f70effa) y no se han tocado.

## Resultado

1. **Los dos soportes del encargo (semillas 243 y 320) quedan refutados.** Tenían W = 0 pero no F = 0: 19 y 16 campos apagados tienen
   ecuación con términos (16 y 14 de ellos ya en la tabla), con cúbicos de coeficiente ±1, por ejemplo (87,1)(111,0)(124,0) y
   (1,0)(70,1)(112,0). La prueba anterior miraba solo «ningún término entero encendido»; falta «ninguno con un solo campo apagado».
   *Exacto: aritmética entera y coeficientes conocidos.*
2. **No existe el soporte que se buscaba.** Ningún conjunto de campos encendidos cumple a la vez: F = 0 idénticamente a todo orden, punto
   con D = 0, ninguna U(1) sobrante con campos del Modelo Estándar y masa (con ≤ 8 vevs) para todas las parejas. Búsqueda por casos
   **completa** (unos 7 a 9 minutos; dos veces: con los términos de grado > 10 por las reglas G, S, H, P, y otra vez usando solo 132 términos
   de grado 11 a 13 que cumplen **todas** las reglas). *Comprobado por código; la parte lineal es de doble precisión.*
3. **Lista completa hasta grado 10: exactamente ocho soportes** (27 campos cada uno, 13 direcciones planas) donde W y F se anulan idénticamente hasta
   grado 10 sean cuales sean los coeficientes (no hay sorteo), con D = 0, sin U(1) sobrante y con todas las parejas. En los ocho hay un
   término de grado 12 permitido por todas las reglas: la simetría es aproximada, no exacta. **Ninguno de los ocho tiene la Yukawa cúbica del
   top** en el H_u ligero, y solo un quark up recibe masa con ≤ 7 vevs. *Comprobado por código, búsqueda completa.*
4. **Sí hay ceros a todo orden, pero con dos parejas sin masa.** 74 soportes hallados (lista parcial) con F = 0 a todo orden, D = 0 y grupo restante sin U(1)
   que toque al Modelo Estándar; cuatro de ellos, E0 a E3, **demostrados en aritmética exacta** (certificados guardados). En la mayoría faltan dos d extra. Solo E0
   y E1 tienen la cúbica del top en el H_u ligero (peso 0,95 y 0,24 en el control). Con una sola pareja corta no se ha hallado ninguno admisible: los tres que
   parecían serlo obligan a alinear los dobletes ocultos y dejan sin romper una U(1) que llevan los quarks y leptones: excluidos.
5. **Punto de la hermana (A2 y «end point 28»): de acuerdo** en lo esencial, con cinco N sin masa contados por mi código (tabla abajo).

Lo que significa: en este contenido, una simetría R exacta y «todas las parejas con masa» son incompatibles, y la aproximada (hasta grado 10) es
incompatible con el top. La vía R no da por sí sola el vacío completo: a todo orden cuesta dos parejas sin masa; los puntos genéricos de la hermana siguen siendo mejores.

**Puntos certificados** (`data/rsym_551d_points_cert.json.gz`, 80 dígitos, F exactamente 0 hasta grado 10 porque ninguna ecuación tiene términos; 16 de 16 generadores
ocultos rotos). El punto se eligió con un paseo corto (3 a 5 minutos) por las direcciones planas; no es el mejor posible.

| Punto | V | vevs | Pasa de 13 | Qué pasa | Qué falla |
|---|---|---|---|---|---|
| lista 0 (F = 0 a grado 10) | 7·10⁻¹⁵¹ | 0,0035 a 0,30 | **6 en 40 de 40 sorteos** | las 2 estructurales, μ (exactamente 0), fuerzas con octete y W3 elegidos (0,05 a 0,22; sin elegirlos 2,0 a 2,3), dimensión 5, **ninguna pareja sin masa** | protón a dimensión 6, top (cero), up, bottom, tau, neutrinos (Dirac cero) |
| E1 (todo orden) | 1·10⁻¹⁶⁴ | 0,0038 a 0,16 | 4 (38 de 40), 3 (2 de 40) | las 2 estructurales, μ, dimensión 5 | dos d sin masa, fuerzas, dimensión 6, top (y_t = 0,35), up, bottom, tau, neutrinos |
| E0 (todo orden) | 7·10⁻¹⁵¹ | 0,0036 a 0,21 | 4 en 40 de 40 | las 2 estructurales, μ (1 a 8 GeV: por debajo de m_S, pero demasiado pequeña), dimensión 5 | Q y un d sin masa, fuerzas, dimensión 6, top (y_t = 0,39), up, bottom, tau, neutrinos |

**Elegidos contra reproducidos.** Lista 0: 6 elegidos (los 3 comunes a todos los puntos, octete, W3 y μ, que aquí es cero y hay que ponerla a mano aunque la comprobación «μ ≤ m_S» la dé por buena) contra 6 de 13. E0 y E1:
además las dos parejas, contra 4 de 13. Las direcciones planas usadas (13, y 11 y 9) van aparte. Que μ, el top de la lista 0 y las parejas que faltan
sean cero **no** depende del sorteo; los valores de las masas sí. N sin masa, con las 6 direcciones comidas quitadas: 5 en la lista 0, 7 en E1 y 15 en E0.
Son peores que A2 (8 de 13) y que el «end point 28» (9 a 10 de 13).


## Cómo se ha hecho y qué garantiza cada paso

**La condición.** Un soporte es el conjunto S de campos con vev. F = 0 en todo punto de S si cada monomio de W tiene al menos dos campos
fuera de S. Se mira con las etiquetas enteras de las reglas (36 filas, matriz A). Control: los 3854 monomios de la tabla cumplen las
reglas en esa forma (0 fallos). La propiedad pasa a los subconjuntos: si S no tiene términos con uno o ningún campo fuera, T ⊂ S
tampoco (un término malo para T usa campos de T más, como mucho, uno; ese uno está en S o fuera, y en los dos casos es malo para S).

**Búsqueda por casos** (`scripts/rsym_551d_cases.py`). Que todas las parejas tengan masa exige, para cada fila o columna de cada bloque (Q, d, L,
e, W3, octete), un monomio de masa de la tabla entero encendido. Se forman las uniones fila a fila, se tiran las que contienen un término
malo conocido, las que no admiten D = 0 con esos campos, las que dejan una U(1) mala o una pareja sin masa en el mayor soporte posible, y
las que contienen a otra. Se aprenden términos de grado > 10 con un programa entero. Llega a cero casos al añadir la columna 1 del bloque d
par (reglas G, S, H, P: 530 términos aprendidos); con solo términos permitidos por todas las reglas (132, de grado 11 a 13) quedan 8 casos que
el árbol cierra. **Control:** sin aprender términos, la misma búsqueda conserva en cada paso los 10 soportes ya conocidos por otra vía y termina con
exactamente ocho (57 casos, todos cerrados).

**Demostración exacta** (`scripts/rsym_551d_proof.py`, órdenes `prove` y `check`). Para cada ecuación (W y cada campo apagado): o hay un vector
racional que prueba que no tiene solución ni con exponentes reales, o los exponentes están acotados por vectores racionales y se prueban
todos los casos, o hay un producto neutro (62,0)(64,0)(65,0) que se puede quitar y los casos restantes son finitos. Los siete
soportes de `data/rsym_551d_allorders.json` quedan probados y `check` repite las comprobaciones desde los vectores guardados.

**D y grupo.** D = 0 incluye la raíz del grupo oculto (dobletes): sus longitudes N_k = |a_k|² + |b_k|² tienen que cerrar un polígono,
N_k ≤ suma de las demás. Si para un doblete la igualdad es forzosa, todos quedan alineados y puede sobrevivir una U(1) que las cargas del soporte no enseñan: se
comprueba aparte (así caen X0 a X2). Para cada soporte de la tabla (E2 y E3 solo por programa lineal) se ha hallado un punto con todos los términos D a cero.

| Soporte | Campos | F = 0 | Parejas | Peso del H_u del top (control) | Rangos u, d, e |
|---|---|---|---|---|---|
| lista, 0 a 7 | 27 | hasta grado 10; término permitido en 12 | todas | 0 | 1, 0, 0 o 1 |
| E0 | 25 | **todo orden, demostrado** | faltan Q y un d; μ con masa | 0,95 | 1, 2, 1 |
| E1 | 23 | **todo orden, demostrado** | faltan dos d | 0,24 | 1, 0, 2 |
| E2, E3 | 23 | **todo orden, demostrado** | faltan dos d | 0 | 3, 0, 1 |
| X0, X1, X2 | 25, 26, 25 | todo orden, demostrado | falta un d | 0 | **excluidos**: queda una U(1) con carga en quarks y leptones |

Los rangos son genéricos, con números al azar de control, hasta 8 vevs (masas) y 7 (Yukawas): no son sorteos de un resultado. En los ocho de la
lista y en E1, E2 y E3 μ es exactamente cero hasta 8 vevs.

**Tercer tipo (un solo vev que rompe la simetría).** Encender un campo más sobre E0 a E3 **nunca** da masa a las dos parejas que faltan; a lo sumo a una. Los casos
buenos son E0 + (57,0) y E2 o E3 + (9,0), donde F se rompe solo a grado 13, y E1 + (64,0), a grado 11: queda una pareja sin masa. Con un solo vev este
tipo no pasa (`data/rsym_551d_third.json`).

## Comprobación del punto de la hermana (primer código)

Punto «A2» y «end point 28» de `s551d_levers_points_quoted.json` @ ebc38b6c, con su W; masas y neutrinos con mi código, 20 sorteos por ley en
multiprecisión (mis sorteos, no los suyos).

| Lo que dice la hermana | Lo que sale aquí | |
|---|---|---|
| A2 es un cero certificado | mismos 185 monomios; diferencia máxima de coeficiente 5·10⁻⁴⁰; V = 6·10⁻⁶⁷ con su convenio | de acuerdo |
| (matiz) | con 48π² exacto V = 4·10⁻³⁵ (su constante es de doble precisión); refinado, 7·10⁻¹⁶³, mismo punto | anotar |
| todas las parejas con masa | ninguna sin masa en 40 de 40 sorteos | de acuerdo |
| fuerzas: falta 0,03 (0,03 a 0,17), nada ajustado, m_S = 10¹¹ | 0,10 a 0,30 (ley A), 0,12 a 0,34 (B); octete = W3 = 10¹¹·¹ GeV; pasa en todos | de acuerdo en el veredicto; el 0,03 es la parte buena de los sorteos |
| 3 elegidos, 8 de 13 | 8 en 16 de 20 y 7 en 4 (A); 7, 8 y 9 en 5, 13 y 2 (B) | de acuerdo |
| μ = 4·10¹² GeV | 3 a 8·10¹² (A), 2 a 13·10¹² (B) | de acuerdo |
| protón, dimensión 6, 5,6 veces el límite | 1,8 a 150 veces, mediana 9 (A); en B pasa en 4 de 20 | de acuerdo; depende del sorteo |
| up/top 1,7·10⁻¹⁰ | 0,8 a 1,5·10⁻¹⁰ (A), 0,5 a 2,6·10⁻¹⁰ (B) | de acuerdo |
| neutrino de Dirac 1,5 a 9,1 MeV | 1,7 a 9,1 MeV | de acuerdo |
| **cinco N sin masa** | **cinco**, quitando antes las 4 direcciones comidas | de acuerdo |
| 28: 3 elegidos, 10 de 13 | 10 en 5 de 20, 9 en 11, 8 en 4 (las dos leyes): 9 típico, 10 alcanzable | de acuerdo en el máximo |
| 28: fuerzas 2,46 sin ajustar nada | 1,75 a 2,17 (A), 1,75 a 2,44 (B) | de acuerdo por poco: extremo alto |
| 28: neutrino 1,6 MeV | 1,6 a 8,8 MeV | de acuerdo; extremo bajo |

**Qué cinco N.** Cuatro están cargados bajo la U(1) oculta que queda: hay 9 N con carga −1 y 5 con +1, así que 9 − 5 = 4 no pueden tener masa;
no se acoplan a L H_u (Dirac exactamente cero). El quinto es neutro: el campo (95,0), con peso 1,0, y es el que da la masa de Dirac de
MeV. Lo mismo en el punto de grado 7 de `551d-real`: cinco N, y el neutrino de Dirac con las direcciones comidas quitadas es de 1200
a 6600 eV (antes escribí 1700 a 4400): la corrección no cambia el veredicto, el fallo de neutrinos sigue.
Las diferencias de la tabla vienen todas de la parte sorteada (grado ≥ 6); lo que no depende del sorteo (cero, parejas, cinco N) coincide.

## Fallos y límites

- **Un error mío anuló varias cuentas intermedias:** las cargas enteras sin reescalar (hasta 4·10⁶) hacían que el programa lineal declarase
  imposibles sistemas con solución. Corregido con cargas ortonormales (3000 soportes contra otro método, 0 desacuerdos); lo anterior con D se
  repitió. Las marcas D de `rsym_551d_all_partial.json` (501 soportes fuertes por la red, lista parcial) son de antes: no usarlas.
- **Otro error mío, corregido al final:** el filtro D no incluía la raíz oculta. Sin esa condición la lista era de doce, y dos de ellos tenían el top;
  un punto de uno de esos dos no convergía en multiprecisión (V = 3·10⁻²³) y así se vio. Con la condición puesta quedan ocho y los dos con top
  desaparecen, y los tres soportes «con una sola pareja corta» quedan excluidos por la U(1) alineada. El resultado 2 se calculó sin ella: es una condición de más, así que «ninguno» sigue valiendo. Las listas anteriores
  (`rsym_551d_sample_*`, `_all_partial`, `_supports`) llevan el filtro incompleto.
- El resultado 2 no es una demostración formal: el filtro D usa programas lineales en doble precisión y los términos aprendidos un programa
  entero (cada término se comprueba en enteros). Las masas se cuentan con la tabla, ≤ 8 vevs: una pareja con masa solo a ≥ 9 vevs contaría como sin
  masa. «Lista de ocho» son los maximales; sus subconjuntos también valen.
- «F ≠ 0 a grado 12» quiere decir que las reglas permiten el término. No se conoce su coeficiente; una suma de niveles nula no está
  comprobada a ese grado. Si alguno se anulase, el resultado 2 se debilitaría. F = 0 (resultados 3 y 4) **no** depende de eso ni del
  signo de ningún coeficiente de grado 6.
- La lista de soportes a todo orden con dos parejas cortas (74) sale de buscar dentro de 173 soportes de una muestra: no es completa.
- Dos veces corrieron a la vez dos procesos míos. Algunas pruebas cortas también junto a la cadena larga.
- Correcciones no perturbativas a W y Kähler no canónico: no considerados. Un código y un autor.

## Propuestas para el registro (sin tocar el registro)

- **R7900** (`symbolic`, exact): *551D40AD725A: the two R-symmetric supports (seeds 243, 320) are not F-flat; W monomials linear in one off field survive with coefficient ±1.*
- **R7901** (`numerical`): *551D40AD725A: no support has F = 0 at all orders, a D-flat point, no extra U(1) on Standard Model states and a mass (at most 8 vevs) for every pair; complete search by cases.*
- **R7902** (`numerical`): *551D40AD725A: exactly eight maximal supports have W = dW = 0 identically to degree 10 with all pairs massive; each is broken by an allowed term of degree 12 and none has the cubic top Yukawa.*
- **R7903** (`symbolic`, exact certificates): *551D40AD725A: four supports (23 to 25 fields) with F = 0 at all orders, D = 0 and no extra U(1) on Standard Model states; two pairs have no mass term up to 8 vevs; two of them keep the cubic top Yukawa.*
- **R7904** (`numerical`): *551D40AD725A: on these four supports no single extra vev gives mass to both missing pairs; three of them reach one missing pair with F broken only at degree 11 to 13.*
- **R7905** (`numerical`): *551D40AD725A: first-code check of the points A2 and end point 28: zero, pairs, five massless N (four chiral under the hidden U(1), one neutral) confirmed.*
- **R7906** (`numerical`): *551D40AD725A: a certified point (V = 7e-151) with F identically zero to degree 10 and every pair massive passes 6 of 13 with 6 numbers chosen; its cubic top Yukawa vanishes.*

## Siguiente paso exacto

Partir de E0 + (57,0): F = 0 hasta grado 12 sin sorteo, top con su Yukawa cúbica y una sola pareja sin masa. Encender un segundo campo pequeño que dé la que
falta (tabla de 2 campos sobre E0 y E1: unas 1400 parejas de campos, minutos con `rsym_551d_third.py` ampliado) y quedarse con las que rompan F a grado
≥ 9. Es una tabla finita, no una búsqueda a ciegas. Aparte: hacer completa la lista de soportes con dos parejas cortas con la misma búsqueda por casos.

## Archivos

`scripts/`: `rsym_551d.py` (etiquetas, D), `_cases` (búsqueda completa), `_tree`, `_proof`, `_orders`, `_list`, `_third`, `_descend`, `_levers`, `_milp`, `_sample`, `_point`.
`data/`: `rsym_551d_cases_{all,table,gshp}.json`, `rsym_551d_list8.json`, `rsym_551d_allorders{,_cert,_two_short}.json`,
`rsym_551d_points_cert.json.gz` (puntos con nombres de campo, vevs de 70 dígitos y su W), `rsym_551d_levers_*`, `rsym_551d_neutral_stored.json`.

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos (abierto, no de memoria).** `reports/551d-real.md` y `reports/551d-structure.md` enteros (rama
`opus-5.5-high/551d-real` @ d30f8c98); `structure_551d.py` (`load`, `Masses`, `cone`, `Rules`, `echelon`, `member`, `rsym`, `orders`);
las cabeceras de `real_551d.py` y `real_551d_mp.py`; `data/structure_551d_rsym.json` (solo la forma y las dos filas que conservan todas
las parejas: semillas 243 y 320, con 19 y 16 campos apagados cuya ecuación F no está vacía por G, S, H, P); de la hermana, solo lectura:
`reports/local-551d-unify.md` (@ 9b446461) y `reports/local-real-w.md` (@ 2c7a1b60); el tablón #857. No se ha lanzado ningún cálculo.

**Objeto.** Contenido 551D40AD725A, carácter 39, los 62 campos sin carga del Modelo Estándar de la tabla de `551d-climb`
(`/tmp/551d-real/X.pkl`, cuentas de W 16, 13, 10, 51, 107, 269, 608, 2780 de grado 3 a 10; se comprueban). Las reglas: G (gauge), S, H, P
en la forma de programa entero de `structure_551d.Rules` (matriz A, lado derecho b para un término de W); N, I y la regla de ceros
(sumas de niveles e imágenes) solo quitan monomios, nunca añaden.

### 0. Definiciones y lo que hay que demostrar

- **Etiqueta** de un campo j: su columna l_j de A (enteros). M = red de las columnas auxiliares. L(S) = red generada por M y las l_j de
  los campos encendidos S. w = b (etiqueta de W). Un monomio de W con exponentes n cumple Σ n_j l_j ∈ w + M (condición necesaria).
- **Soporte R débil** (lo que buscó `rsym`): w ∉ L(S). Ningún monomio de W está entero encendido. No basta para F = 0.
- **Soporte R fuerte:** w ∉ L(S) **y** w − l_j ∉ L(S) para todo campo j apagado. Entonces todo monomio de W tiene grado total ≥ 2 en
  campos apagados, luego ∂W/∂φ = 0 para todo campo en todo punto del soporte y a todo orden, sin sorteo y con cualquier coeficiente.
  Aritmética entera exacta (`echelon`, `member`).
- **Lema que se usa (se escribe la prueba en el informe):** todo subconjunto de un soporte fuerte es fuerte. Por eso la lista completa es
  la de los soportes fuertes **maximales**, y se enumeran por vuelta atrás (incluir/excluir con poda exacta).
- **Control de las reglas:** todos los monomios de W de la tabla (grado 3 a 10) tienen que cumplir Σ n l − w ∈ M; si alguno no, la forma de
  red de las reglas está mal y se dice antes que nada. Lo mismo para las entradas de los tensores de masas con el w correspondiente.
- **Prueba más fina (holomorfía):** un soporte que no es fuerte por la red puede tener igualmente todas las ecuaciones vacías porque los
  exponentes tienen que ser ≥ 0. Para cada campo apagado j: (i) programa lineal real (n ≥ 0, auxiliares de la regla H y P ≥ 0): si no tiene
  solución, la ecuación está vacía a todo orden (certificado de Farkas); (ii) si lo tiene, programa entero con exponentes ≤ 40: «vacía
  hasta exponente 40» no se escribe como «a todo orden». (iii) Además se cuenta qué monomios **de la tabla** (W real, grado ≤ 10, los 76
  ceros fuera) son lineales en j con el resto encendido, y su coeficiente si es exacto (grado 3, 4) o calculado (grado 5).

### 1. Los dos soportes (semillas 243 y 320) y la lista

Para cada uno: (a) fuerte por la red, sí o no; (b) la lista de campos apagados con ecuación no vacía, con el número mínimo de vevs y si
el monomio mínimo está en la tabla y con qué coeficiente; (c) **refutado** si hay al menos un monomio de la tabla de grado ≤ 5 con
coeficiente conocido no nulo lineal en un campo apagado y con el resto encendido (entonces F ≠ 0 en el punto genérico del soporte);
**demostrado** si es fuerte, o si todas las ecuaciones están vacías por (i); **sin decidir** en otro caso (se dice qué falta).
(d) Si queda refutado: cascada exacta. Una ecuación de un solo término (hasta el grado comprobado) obliga a apagar uno de sus campos;
se sigue cada rama (profundidad ≤ 6) hasta un subsoporte sin ecuaciones de la tabla, y se le aplican (a) a (c) y el cono D.
**Lista completa:** todos los soportes fuertes maximales de los 62 campos. Si la vuelta atrás termina, la lista es completa (se dice el
número de nodos); si no termina en 60 minutos, se da lo hallado, el número de ramas abiertas y se dice «parcial». Para cada soporte
fuerte maximal: tamaño, rango de las cargas, cono D, U(1) sin romper y campos del Modelo Estándar cargados bajo ellas.

### 2. Términos D y grupo que queda

Cono D exacto: programa lineal con las cargas enteras y el vector de Fayet-Iliopoulos de la tabla (el mismo de `cone`, con |v|² ≤ 0,36 y
también sin cota), y después solución racional exacta comprobada (fracciones). Como un subconjunto de un fuerte es fuerte, la pregunta es
si **dentro** de cada fuerte maximal hay un punto D-plano: basta el cono del maximal entero con v ≥ 0 (campos a cero permitidos). Se da:
campos obligados a cero por D (programa lineal por campo), el soporte efectivo, direcciones planas complejas (campos − rango), el rango
de las cargas (14 = todo roto; la raíz oculta rota si un doblete suyo tiene vev), y para cada U(1) sin romper la lista de estados con
carga del Modelo Estándar que la llevan. **Excluido** si una U(1) sin romper tiene estados quirales del Modelo Estándar cargados de modo
que no es la hipercarga (se dice cuáles); una U(1) oculta que solo llevan singletes o parejas se anota (deja N sin masa), no excluye.

### 3. Masas (solo en soportes que pasan 1 y 2)

Orden consistente y W real hasta grado 5 como en `551d-real` (variante Z0; resto sorteado, leyes A y B, sorteo A0 y semillas 2001, 3001).
En un soporte fuerte el punto no depende de W: no hay descenso de F, solo D = 0; el punto se elige en el conjunto D-plano (los módulos
elegidos se cuentan como direcciones planas usadas, aparte). Antes de cualquier número: **cota sin sorteo** del rango de cada bloque de
parejas (Q, d impar, d par, Higgs, L, e, W3, octete) con los términos de la tabla (≤ 8 vevs) y a todo orden (patrón del programa entero),
y el número mínimo de vevs con que entra cada pareja. Si una pareja solo toma masa con más de 8 vevs (fuera de la tabla), su masa se
estima como coeficiente de orden uno por el producto de vevs del monomio mínimo y se marca «fuera de la tabla, estimación»: no cuenta
como reproducida ni como fallo calculado. Con lo que sí está en la tabla: `real_551d_mp.py checks` (multiprecisión, umbral de «sin masa»
1e-40 relativo como en `551d-real`), 20 sorteos por ley en multiprecisión, las trece comprobaciones sin cambio, μ, top, W3/octete con
el coeficiente calculado −7,040 ± 0,031 (iguales), neutrinos (Dirac o Majorana y valor), electrón. Cuenta «N elegidos contra M de 13»
y tabla de qué no depende del sorteo. Si ningún soporte pasa 1 y 2, esta sección se limita a las cotas sin sorteo.

### 4. Si ninguno sirve

Se dice qué condición falla en cada soporte (ecuación F no vacía, cono D, U(1) con campos del Modelo Estándar, pareja sin masa a todo
orden) y se examina sin búsqueda nueva el tercer tipo: soporte fuerte S más **un** campo φ encendido con vev pequeño ε que rompe la
simetría. Para cada fuerte maximal con cono D y cada campo φ apagado: orden mínimo (programa entero) con que aparece un término en
alguna ecuación F al encender φ, es decir la potencia de ε y de los demás vevs de la primera violación; y qué parejas ganan masa. Es una
tabla de órdenes, no una búsqueda de ceros.

### 5. Guardado

Soportes y puntos certificados en `.json.gz` con nombres de campo, vevs y coeficientes en texto de ≥ 50 dígitos, en el formato de
`real_551d_mp.cert` (el que lee `s551d_unify.py`); para un soporte fuerte el certificado lleva además la prueba (los caracteres o la
forma escalonada que excluyen w y w − l_j).

### Veredicto y límites conocidos de antemano

*Candidato*: un soporte demostrado (F = 0 a todo orden), D-plano, sin U(1) excluyente, que pasa las 13 en ≥ 5 % de los sorteos con las
dos leyes. *Abierto*: existe soporte demostrado y D-plano pero falla alguna comprobación no experimental, o no hay soporte demostrado y
nada lo excluye. *Apartado*: solo con fallo experimental o matemático demostrado. «No encontrado» no es «imposible».
Límites: las reglas G, S, H, P en forma de red son condición necesaria de los monomios (se comprueba contra la tabla hasta grado 10, no
más allá); la tabla y sus tensores llegan a grado 10 y 8 vevs; coeficientes de grado ≥ 6 sorteados; Kähler canónico; correcciones no
perturbativas a W no consideradas; un código y un autor. Un proceso, `nice -n 10`, ≤ 2,5 GB; cinco horas.
