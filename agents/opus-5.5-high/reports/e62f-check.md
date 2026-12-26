# Comprobación independiente del punto de grado 8 de E62FC0CF2572

`opus-5.5-high` (Opus 5.6), tarea e62f-check, 2026-12-25. IDs R7540 a R7549, solo propuestas. El criterio, escrito antes de calcular, está al final sin cambios.

# Resultado

**El vacío de grado 8 existe, y también hay vacío a grado 9 y a grado 10 si se encienden más campos.** Lo confirmo con código propio y cinco sorteos de coeficientes. Pero **el modelo no queda completo en ninguno de los tres**: al contar cada masa hasta el orden en que F = 0 está resuelta, sobran dos pares de quarks d sin masa. Las fuerzas no se juntan (falta alrededor de 5 o más en 1/α) y el neutrino sale con masa de Dirac enorme.

**Veredicto: abierto.** No cumple «vivo», porque a grado 9 fallan las masas y el top. No cumple «apartado», porque la obstrucción de grado 9 se evita con más vevs y el protón está protegido.

| Punto de e62f-set | Mi resultado | |
|---|---|---|
| Espectro, 58 campos invariantes, 14 cargas rotas, ningún grupo oculto | iguales; mi espectro coincide estado a estado con el publicado (256 campos) | **de acuerdo** |
| W → −W | la simetría existe en la red; no prohíbe ningún término neutro hasta grado 9 | **de acuerdo** (no he recontado los 162 términos de matriz) |
| F = D = 0 a grado 8 | cinco sorteos de cinco, V ≤ 10⁻¹⁶⁴; 19 ecuaciones, 18 independientes, mismos números de términos | **de acuerdo** |
| Todos los pares con masa, a 8 vevs | sí con esa cuenta | **de acuerdo en la cuenta, en desacuerdo en la conclusión**: esos términos son de W de grado 9 y 10, donde ese punto ya no cumple F = 0. A su orden (6 vevs) faltan dos pares d y uno e |
| Up, down y leptones de rango 3 | sí a 8 vevs; a su orden, up tiene rango 2 | igual que la fila anterior |
| Sin μ | nulo hasta 8 vevs | **de acuerdo** |
| El mismo conjunto muere a grado 9 | sí: ∂W/∂111.0 es un solo producto | **de acuerdo**, y tampoco hay nada que lo compense a grado 10 |
| «Podría hacerlo un conjunto distinto» | **hecho**: con 9 vevs más hay solución a grado 9, y con 8 más a grado 10 | nuevo |

# 1. El vacío a grado 8

Cinco sorteos independientes, con coeficientes invariantes bajo el grupo oculto y bajo W → −W (*numerical*, 90 cifras).

| Sorteo | V | mayor residuo relativo | mayor vev | menor vev |
|---|---|---|---|---|
| 1 | 2,0·10⁻¹⁷³ | 6·10⁻⁸⁸ | 1,25 | 0,009 |
| 2 | 2,1·10⁻¹⁷³ | 9·10⁻⁸⁸ | 1,27 | 0,004 |
| 3 | 1,0·10⁻¹⁷² | 1·10⁻⁸⁷ | 1,34 | 0,009 |
| 4 | 1,4·10⁻¹⁶⁴ | 1·10⁻⁸³ | 1,44 | 0,007 |
| 5 | 5,0·10⁻¹⁷⁰ | 4·10⁻⁸⁶ | 1,20 | 0,014 |

Los vevs van en unidades de 1/√α'. Los he bajado andando por las cuatro direcciones planas complejas que quedan. Son de orden 1, así que **la serie en vevs no está controlada**: cada grado pesa como el anterior. El otro cálculo llegó a 0,75 y 0,92, con otros sorteos.

# 2. Las masas dependen del orden al que se cuenta

Un término de masa con k vevs es un término de W de grado k + 2. Si F = 0 se resuelve con W cortado en grado 8, solo son coherentes las masas de hasta 6 vevs.

La prueba está en el par de dobletes que se come la rotura del SU(3) débil. Tiene que quedar exactamente sin masa. Con 6 vevs lo está (4·10⁻¹⁶ o menos). Con 8 vevs adquiere una masa falsa de 5·10⁻⁴ a 6·10⁻², según el sorteo.

| Cuenta | pares d sin masa | pares e sin masa | rango up | H_u ligero | y_t/g (parte cúbica) |
|---|---|---|---|---|---|
| Grado 8, 8 vevs (la de e62f-set) | 0 (el menor, 10⁻⁷ a 10⁻⁴) | 0 | 3 | mezcla de 21 y 83 | 0,35; 0,89; 0,93; 1,16; 0,91 |
| Grado 8, 6 vevs (coherente) | 2 | 1 | 2 | solo 83 | 0 |
| Grado 9, 7 vevs (coherente) | 2 | 0 | 2 | 83, con 0,4 a 6 % de 21 | 0,005 a 0,08 |
| Grado 10, 8 vevs (coherente) | 2 | 1 | 3 (sorteo 4: 0) | casi todo 83 | 0 a 0,07 |

**Por qué faltan los pares d.** Con vevs al azar en los mismos campos las seis masas salen distintas de cero. En los puntos con F = 0 se anulan entradas enteras: las de 37.0 y 80.0 con 87.0 bajan de 10⁻⁶ a 10⁻²⁰. Quedan dos filas que solo tocan el campo 90.0, y una combinación se queda sin masa. Lo he visto en los cinco sorteos a grado 9 y a grado 10 (*numerical*). 

La causa se ve escribiendo las entradas en invariantes del grupo oculto. Cada una es una suma de contracciones como 56.5·(103.2·0.0 ± 103.0·0.1), (109·103)·70, 98·51, 111·(7·73) y 8·(109·73). Son las mismas que aparecen en las ecuaciones F de 86.0, 113.0 y otros campos. En los puntos de grado 9 y 10 cada contracción se anula por separado: los dos sumandos se cancelan hasta 2·10⁻¹⁶ de su tamaño (*numerical*, `e62f_check_invariants.py`; 8·10⁻¹⁴ en el punto sin refinar del sorteo 4). Por eso desaparecen las entradas 37.0–87.0, 80.0–87.0 y la fila 116.0. Las masas pequeñas de e62f-set aparecen a 7 u 8 vevs, donde su punto no cumple F = 0. Creo que miden ese incumplimiento (*heuristic*).

# 3. Grado 9 y grado 10

**Con los 37 campos, no.** A grado 9 se encienden siete términos, todos con 31.0·40.0·41.0·44.0·73.2; a grado 10, otros seis. El campo 111.0 aparece solo en uno, 9.1·58.0·111.0·98.2 por esos cinco. En lenguaje de invariantes es un solo producto ε(44, 73, 98·9)·58·111 y no puede cancelarse. Vale para W cortado en grado 9 o 10 (*symbolic*, con coeficiente no nulo).

**Con más vevs de la misma clase Z₃, sí.** He encendido poco a poco los términos nuevos desde el punto de grado 8.

| Sorteo | Grado 9: V, mayor vev | Grado 10: V, mayor vev |
|---|---|---|
| 1 | 2·10⁻¹⁶⁹; 1,28 | 3·10⁻¹⁶³; 1,23 |
| 2 | 2·10⁻¹⁷⁹; 1,25 | 4·10⁻¹⁷⁷; 1,29 |
| 3 | 1·10⁻¹⁵⁷; 1,24 | 1·10⁻¹⁵⁶; 1,24 |
| 4 | 1·10⁻¹⁶⁸; 1,27 (un vev de 5·10⁻¹⁰) | 6·10⁻²⁸, **no pasa** el listón de 10⁻⁵⁰ |
| 5 | 2·10⁻¹⁶⁶; 1,27 (un vev de 3·10⁻⁸) | 3·10⁻¹⁶²; 1,27 (un vev de 3·10⁻⁹) |

- **Grado 9:** 46 campos, los 37 más 7.1, 51.1, 51.3, 52.1, 72.0, 72.1, 73.1, 103.0 y 103.2. Los otros 12 de la clase quedan en cero cumpliendo sus ecuaciones. Quedan cinco direcciones planas complejas.
- **Grado 10:** 45 campos. El 46.0 se apaga, y con él desaparece la masa de un par e.
- En los puntos comprobados sigue quedando solo la Z₃, sin grupo oculto.

**El top se puede arreglar, al menos en un sorteo.** En los conjuntos anteriores el campo 21, que tiene el top cúbico, gana masa con un solo vev, el de 41.0. Empezando a grado 10 con los 58 campos, 69.0 queda encendido (47 campos, V = 4·10⁻¹⁶⁷, 4·10⁻¹⁶⁰ y 1·10⁻¹⁶⁶ en los sorteos 1 a 3). En el sorteo 1 he andado hasta apagar 41.0 y 75.0: 45 campos, V = 9·10⁻¹⁷⁴, vev mayor 0,89. Allí el H_u ligero es el campo 92, que también tiene top cúbico, y y_t/g = 1,26. μ sigue nulo a 8 vevs. A cambio quedan dos pares d y uno e sin masa, otro par d a 3·10⁻⁸ y el up sin masa. En el sorteo 2 el mismo paseo acaba apagando ocho campos y no lo he podido refinar; en el 3 apenas mueve H_u. Con 69.0 encendido y sin ese paseo, μ deja de ser cero (de 5·10⁻⁴ a 2·10⁻²).

# 4. Lo que no se había mirado

**Fuerzas: no pasan.** Fallo mínimo en 1/α, con la escala de supersimetría libre entre 10³ y 10¹² GeV.

| Cuenta | un lazo | dos lazos | dos lazos, pares sin masa puestos a una masa común libre |
|---|---|---|---|
| Grado 8, 8 vevs | 5,4 a 6,1 | 5,1 a 5,7 | – |
| Grado 8, 6 vevs | 13 a 14 | 13 a 14 | 5,7 a 6,3 |
| Grado 9, 7 vevs | 9,0 a 11,8 | 8,5 a 11,4 | 5,0 a 7,8 |
| Grado 10, 8 vevs | 14 a 16 | 14 a 16 | 6,1 a 6,8 |

Rangos de los cinco sorteos. Los dos lazos llevan solo términos de gauge del modelo mínimo. No hay umbrales de cuerda.

**Protón: protegido exactamente.** La Z₃ es −(B + L) módulo 3, salvo hipercarga (*symbolic*). Es exacta en W, en K y para el intercambio de cualquier estado pesado.

| | Prohibido a todo orden en vevs | Permitido |
|---|---|---|
| Dimensión 4 | udd, QLd, LLe, LH_u | μ H_u H_d, LH_uN |
| Dimensión 5 | QQQL, uude, QQQH_d, QueH_d, LLH_uH_u, LH_uH_uH_d | QuQd, QuLe |
| Dimensión 6 | QQu†e†, QLu†d† | uddNN |
| Más | NN (Majorana) | NNN, LLeN, QLdN, QQQLNN |

Solo se permite ΔB = 1 con ΔL = −1 o 2 módulo 3. Un protón podría decaer si hubiera varios N ligeros; no he calculado ese ritmo. **μ no está prohibido por la Z₃**: que sea cero hasta 8 vevs depende del conjunto.

**Neutrinos: no pasan.** NN está prohibido, así que no hay balancín: el neutrino es de Dirac. El mayor acoplo es 0,03, 0,05 y 0,14 en tres sorteos a grado 9, cuando haría falta alrededor de 10⁻¹³. Los otros dos son cero a ese orden. El primer término L H_u N aparece sin ningún vev.

**Grupos ocultos:** ninguno. Se rompen las ocho raíces ocultas y los 14 U(1).

# 5. Los doce puntos

Columnas 1 y 2 copiadas de `a2cubed-28-joint.md` y `b565-walk.md` (columna 23/1). Las otras son mías; donde hay varios sorteos doy el rango.

| Punto | contenido 28 | B565 23/1 | E62F, grado 8 a 8 vevs | E62F, grado 9 coherente | E62F, grado 10 con top (un sorteo) |
|---|---|---|---|---|---|
| 1. F = 0 | ✔ hasta 8 | ✔ hasta 8 | ✔ hasta 8, vev 1,2–1,4 | ✔ hasta 9, vev 1,3 | ✔ hasta 10, vev 0,9 |
| 2. μ | ~ 8·10¹¹ GeV | ✔ 8·10⁹ | ✔ cero hasta 8 vevs | ✔ cero hasta 7 | ✔ cero hasta 8 |
| 3. H_u ligero del top | ✔ 1,00 | ✘ 10⁻¹² | ~ 0,28 a 0,92 | ✘ 0,004 a 0,06 | ✔ 1,00 |
| 4. pares de color | ✔ | ✔ | ✔ (pero ver sección 2) | ✘ faltan 2 d | ✘ faltan 2 d |
| 5. pares e | ✔ | ✔ | ✔ | ✔ | ✘ falta 1 |
| 6. pares L | ✔ | ✔ | ✔ | ✔ | ✔ |
| 7. fuerzas (dos lazos) | ✘ 6,3 | ~ 1,3 | ✘ 5,1–5,7 | ✘ 8,5–11,4 | ✘ 16 |
| 8. protón dim 5 | ✔ 3·10⁸ | ✔ 4·10⁷ | ✔ prohibido | ✔ prohibido | ✔ prohibido |
| 9. protón dim 6 | ~ 33 % | ✔ | ✔ prohibido | ✔ prohibido | ✔ prohibido |
| 10. up | ✔ | ✔ jerarquía, y_t 0,002 | ~ rango 3, charm/top 0,1–0,5 | ✘ rango 2 | ✘ rango 2 |
| 11. bottom/top | ~ 0,59 | ~ 0,09 | ~ 0,13–0,6 | ~ 0,04–5 | ✔ 0,04 |
| 12. tau/bottom | ✔ 0,69 | ~ 0,07 | ✔ 0,6–13 | ✔ 0,3–12 | ✔ 6 |
| y_t cúbico / g | 0,8 | 0,002 | 0,35–1,16 | 0,005–0,08 | 1,26 |
| neutrino | no medido | ✔ 0,21 eV | ✘ Dirac | ✘ Dirac | ✘ Dirac, acoplo 1,0 |

Las fuerzas de las columnas 1 y 2 son las de sus informes, no rehechas. B565 tiene después otro vacío con y_t 0,79 y fuerzas 3,0, que no se mantiene a grado 9. **E62F gana en el protón y pierde en fuerzas, pares d y neutrinos.**

# Qué está calculado y qué supuesto

- **Exacto:** espectro, reglas de selección, W → −W en la red, grupo que queda, tabla de la Z₃.
- **Numérico:** los vacíos, las masas y los rangos.
- **Supuesto:** los coeficientes de grado 4 o más son números al azar de orden 1. Los tamaños son ejemplos; valen los ceros y los rangos. El 1,26 del top cúbico viene de las tablas publicadas; las demás constantes cúbicas también son al azar.
- K canónico. Sin supersimetría rota, módulos fijados ni otras torsiones.
- No he buscado en las clases de 54 y 50 campos. «No encontrado» no quiere decir «imposible».
- El otro cálculo se leyó después de tener mi grado 8, sus masas y las primeras soluciones a grado 9. Mis listas a grados 6 y 7 tienen 139 y 361 términos, y las suyas 138 y 358. En las mías hay cuatro con coeficiente cero, que son justo la diferencia en número; no he comparado uno a uno.

# Títulos propuestos para el registro

- R7540 (numerical): *An independent code reproduces the spectrum of E62FC0CF2572, the 58 Z3-invariant neutral fields and the F equations of the 37-vev set up to degree 8.*
- R7541 (numerical): *On that set F = D = 0 is solved with W cut at degree 8 for five of five draws of generic coefficients, V < 1e-160.*
- R7542 (numerical): *With mass terms counted to the order at which F = 0 is solved, two pairs of d quarks stay massless in the vacua of E62FC0CF2572 found at degrees 8, 9 and 10.*
- R7543 (symbolic): *With only those 37 vevs dW/d(111.0) is a single product up to degree 10, so the set has no solution at degree 9 or 10.*
- R7544 (numerical): *With 46 vevs of the same class F = D = 0 is solved with W cut at degree 9 for five of five draws, and with 45 vevs at degree 10 for four of five.*
- R7545 (symbolic): *The Z3 of E62FC0CF2572 acts as -(B+L) mod 3 up to hypercharge: it forbids dimension 4, 5 and 6 proton decay into Standard Model fields and all Majorana masses, and allows mu.*
- R7546 (numerical): *In the vacua of E62FC0CF2572 found so far the three gauge couplings miss each other by about 5 or more in 1/alpha at two loops.*
- R7547 (numerical): *One vacuum at degree 10 has a light H_u with the full cubic top coupling and no mu up to 8 vevs, with two d pairs and one e pair massless.*
- R7548 y R7549: sin usar.

# Siguiente paso exacto

Los puntos hallados viven en una rama donde cinco contracciones ocultas valen cero. Falta ver dos cosas. Primero, si en esa rama algún invariante de más de 8 vevs da masa a los dos pares d. Segundo, si hay otra rama, con los 58 campos y esas contracciones distintas de cero, que cumpla F = 0 a grado 9. Si las dos respuestas son no, E62F se aparta.

# Archivos

`scripts/e62f_check_{spectrum,names,rules,halfturn,wsign,phases}.py` (espectro y reglas), `e62f_check_vacuum.py` (F, D y precisión múltiple), `e62f_check_matter.py`, `e62f_check_physics.py`, `e62f_check_run.py` (todas las pruebas, en orden), `e62f_check_invariants.py`. `data/e62f_check.json`: vevs, residuos, masas y fuerzas. En ese archivo «degree 1058» es el grado 10 empezado con los 58 campos y «degree 1030» el mismo después del paseo del top.

# Criterio, escrito y subido antes de calcular

**Qué se toma de fuera.** La definición del modelo (`data/wide2.json`: h, s, marco, orden, torsión; red del caso 13) y, de `local-e62f-set`, los nombres de los 37 campos encendidos con sus números cuánticos y su informe. No se leen sus programas `e62f_set_{rules,search,tree,point,full,deep,halfturn,halfphase}.py` ni sus valores hasta tener resultado propio.

**Código propio.** Espectro: los giros de orden 3 se absorben en una red nueva y queda un solo giro de orden 2. Reglas: conservación de momentos izquierdos y derechos, momento H, sectores, parte impar, W → −W probada en la red. W en combinaciones invariantes del grupo oculto. D de los 22 generadores de Cartan y de todas las raíces sin masa.

**Vale como espectro** si coincide estado a estado con el motor publicado y es N = 1, tres familias y sin anomalías fuera de Green–Schwarz.

**Punto 1, «el vacío existe a grado 8».** Sí, si con cinco sorteos independientes de los coeficientes (invariantes bajo el grupo oculto y bajo W → −W), partiendo de semillas mías, se llega a F = D = 0 con: V < 1e-50 en precisión múltiple; residuo relativo de cada ecuación < 1e-20 (|ecuación| / suma de módulos de sus términos, también la de los campos apagados); y los 37 vevs distintos de cero (> 1e-6) o, si alguno se apaga, se dice. Con menos de cinco sorteos resueltos: «parcial» y cuántos.
**Punto 2.** Rangos y masas contados en el punto refinado. Cero quiere decir < 1e-25 relativo. Todos los pares con masa, salvo un par de Higgs; up, down y leptones de rango 3; μ nulo hasta 8 vevs.
**Punto 3, lo que ella no miró.** (a) y_t = acoplo cúbico × solapes, con el H_u, Q y u ligeros normalizados: pasa si y_t ≥ 0,4 en la escala de cuerda. (b) Fuerzas: masas de los pares en el punto, un lazo, con el desplazamiento de dos lazos; pasa si falta ≤ 1 en 1/α tras ajustar la escala de supersimetría y el dilatón. (c) Neutrinos: existe un Majorana de los N y su orden. (d) Protón: tabla de operadores de dimensión 4, 5 y 6 que la Z₃ prohíbe exactamente, y qué permite. (e) Grupos ocultos que quedan.
**Punto 4.** Grado 9 y 10: lista completa de términos de W con todos los campos encendidos y de ecuaciones nuevas. El término a 9 vevs solo mata el punto si no hay cancelación posible: se escribe W en combinaciones invariantes y se mira si la parte encendida puede anularse con sus derivadas (número de invariantes independientes, peso común). Después se intenta resolver a grado 9, desde el punto de grado 8 y con más vevs de la misma clase Z₃. «Sobrevive» = V < 1e-50 a grado 9 con los puntos 1 y 2; si no se encuentra, «no encontrado», nunca «imposible» sin prueba.

**Veredictos.** *vivo*: sobrevive a grado 9 con masas, rangos y sin μ. *abierto*: el grado 8 se confirma y el 9 queda sin decidir. *apartado*: falla el grado 8, o el grado 9 tiene una obstrucción demostrada, o falla el protón o el top sin arreglo a la vista.
Los coeficientes de orden mayor que 3 son genéricos: nada de lo que dependa de su valor es una predicción.
