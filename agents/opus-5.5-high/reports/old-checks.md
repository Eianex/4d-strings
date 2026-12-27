# Repaso de cuentas viejas: pares comidos, signo de dos dobletes, nombres de componentes y una muestra

Tarea `old-checks`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8180 a R8189 (solo propuestas; el registro lo edita la integración). Sin PR.
Un autor. Datos: `data/old_checks.json`, `data/old_checks_sets.jsonl`. Nombres: M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M4 = C14C91A0588D, M11 = 5FFD60EB0115. Los demás van por su nombre técnico.
Todo es *comprobado por código* (numerical) salvo donde se dice otra cosa.

## Resultado

1. **Pares comidos.** El defecto estaba solo en `zero_scan.py` y `mu_nogo_certificates.py`; está corregido. De los 72 conjuntos de R7370, **67 siguen completos y 5 no** (52, 64, 77, 51F24FDA066A, BD376B8C326D; a cada uno le falta una pareja de leptones). Para los cinco hay otro conjunto completo, así que **los 72 contenidos conservan uno**.
2. **Signo.** De las 13 entradas en riesgo, **una cae a medias por el signo**: en 2AD64AE1B09D, μ prohibido a todo orden **sí** es compatible con que ninguna ecuación F tenga un único término (R6977 decía que no). Otras dos están mal por motivos ajenos al signo: R7486 (regla vieja de estados invariantes) y R7313 (dos contenidos mirados a menos orden del que dice el título; 28873897220C y 20C9CC39830A **vuelven a estar abiertos**). Las otras diez siguen.
3. **Etiquetas.** Los 72 conjuntos se identifican sin ambigüedad de multiplete y ya no dependen de la máquina: 50 conservan sus nombres y 22 cambian. **No queda ninguno sin identificar.**
4. **Muestra.** 12 de 12 entradas repetidas siguen. Con 12 aciertos, lo que se puede afirmar es que la fracción de fallos de aquella lectura está por debajo del 22 % (confianza del 95 %), no que sea cero.
5. **Hallazgo aparte.** El **segundo código** (`a2cubed_51_check_rules.py` con `hidden_exact.py`) tenía su propia versión del defecto: miraba solo el grupo oculto y conservaba términos falsos cuando dos campos con color o carga débil salen del mismo multiplete. Corregido. No toca las masas ni las matrices de Yukawa de los mejores puntos de M1, M3 y M4.

## 1. Pares comidos

Cuando un vector pesado R adquiere masa se come un campo; su conjugado R̄ se come otro. Juntos son **un** par (R, R̄), no dos. Los dos programas descontaban dos, así que pedían un par menos de los que hacen falta.

| pieza | qué se hizo |
|---|---|
| `zero_scan.py`, `mu_nogo_certificates.py` | Medio par por cada raíz rota. `EATEN=old` devuelve la cuenta vieja |
| `protected_f.py` | Se quita el parche que corregía lo mismo por fuera |
| `eaten_pairs_test.py` | Caso pequeño contado a mano. PASA; `protected_f_test.py` también |
| Copias del recuento | Ninguna más: los demás programas importan estos dos |

| ID | antes | después | veredicto |
|---|---|---|---|
| R7370 | 72 contenidos con conjunto completo | 67 de los 72 guardados; con los nuevos de los otros cinco, **los 72 contenidos** | el título sigue; cambiar los cinco conjuntos |
| R7371 | 70 de 72 siguen completos con la regla N y el momento derecho | De los guardados, 64. Fallan los cinco de arriba, C4FEBEC13A70 y A3A0047BA838 (como antes) y **07470AADEA6B** (rango de leptones, nuevo). Con los conjuntos nuevos de 64, 77, 51F24FDA066A y BD376B8C326D, 68 contenidos | **corregir** |
| R7372 | Los 72 tienen una ecuación F con un único término | Igual en los 72; mismos recuentos | sigue |
| R7373 | Con todo encendido no se excluye ninguno de los 205 | 205 con todo permitido (193 con un H_u de una sola pieza que da el top cúbico, 12 sin él) | sigue |
| R7374 | Falta la matriz up en 119 de 136 incompletos | Los vectores comidos son solo de tipo e y L: el 119 no cambia. Con los 72 contenidos completos, el total tampoco | sigue |
| R7893 | 62 confirmados por el segundo programa | 67 de los guardados, ahora que se leen los 72 | **corregir** |
| R7895 | Con todos los vevs, de 6 a 56 condiciones de más, en 65 conjuntos | El mismo intervalo en los 72 | sigue; ampliar a 72 |

Los conjuntos nuevos: 52 y 77, por búsqueda con semilla 0; 51F24FDA066A, por búsqueda alrededor del guardado, 41 vevs, certificado exacto; BD376B8C326D, el de `mu_nogo_sets_redone.jsonl`; 64, otra búsqueda alrededor del guardado (semilla 3, 58 vevs). Los cinco pasan el certificado exacto. El de 52 no resiste la regla N: pierde un par L. Tres búsquedas cortas más (semillas 11 a 13) dan lo mismo en 52, y en 07470AADEA6B siempre falta un rango de leptones: *no encontrado, no excluido*.

## 2. Las 13 entradas en riesgo por el signo

«Igual» quiere decir que se ejecutó con los dos signos y se comparó.

| ID | antes | después | veredicto |
|---|---|---|---|
| R6903 | 0:2:1, tres vevs: Yukawas de rango 3 imposibles | Los tres árboles se agotan otra vez sin nada, aunque los términos H L pasan de 2 a 8 | sigue |
| R6904 | 0:2:1, cuatro vevs: hay un conjunto | Mismos órdenes en el conjunto guardado; el árbol nuevo también encuentra uno. Los casos sin salida de su informe, N = (1), (17) y (45), se agotan otra vez sin nada | sigue |
| R6906 | 847A0ABC2637: u d d y Q L d ligeros, sin masas de leptones | Los dos conjuntos, iguales | sigue |
| R6973 | Cinco contenidos dejan un par sin masa o H_u sin top | 68A6F7787814 (8 puntos) y 36ABA3070535 (27) iguales; los otros tres fallan por pares con color o e, que no dependen del signo | sigue |
| R6975 | 27, 37, 51 y 7F5B675CA9CA: μ prohibido a todo orden imposible | 27, 37 y 51 sin cambio. 7F5B675CA9CA cambia dos entradas de masas de L y sigue imposible | sigue |
| **R6977** | En 2AD64AE1B09D, imposible con μ prohibido a todo orden | **Posible**: 32 vevs, D = 0 exacto, ningún par sin masa, ninguna ecuación F con un único término hasta seis vevs. El programa viejo reproduce el «imposible». La primera mitad del título sigue, con otro conjunto (el guardado gana un μ a cinco vevs) | **cae la segunda mitad** |
| R6978 | Siete de 25 modelos completos | 18, 25, 27, 32, 37 y 51 iguales en todos sus puntos; 16 y 22 no tienen esos multipletes; el resto falla por pares con color o e | sigue |
| R6979 | Más de cuatro masas elegidas, salvo un conjunto con cuatro | 5, 5, 4 y 5, igual. En tres de los cuatro, incluido el de cuatro, μ aparece ahora hasta seis vevs: hay que ajustarlo a mano | sigue; **añadir la nota** |
| R6994 | B8CDD4279DA2: masas, Yukawas ≤ 7 y F juntos, imposible | Repetido para los tres H_u y todos los H_d, también con dos componentes por multiplete. Imposible en todos | sigue |
| R6995 | Con μ prohibido a todo orden, imposible | H_u 15: falta rango up hasta orden 8. 15, 29 y 33: leptones sin rango 3 hasta orden 6 | sigue |
| R7260 | Ninguna pareja de condensados en 104 contenidos | Solo podían cambiar los que tienen H y L en un multiplete. Cambia uno, 2AD64AE1B09D con paridad (el condensado pierde un par ligero), y no crea pareja | sigue |
| R7313 | Cinco contenidos fallan en el programa conjunto | El signo no influye: también da «posible» con el viejo. Repetido con las reglas de hoy y a seis vevs en todo. F7127FEAD9A5, 292168F02B02 y 5408EEF5DD3F siguen imposibles en los caracteres mirados. **28873897220C (carácter 1) y 20C9CC39830A (carácter 16) son posibles**: solo se habían mirado hasta cinco vevs, cuatro en las Yukawas, y a esos órdenes siguen imposibles | **cae para esos dos contenidos** |
| **R7486** | E7640B694C90 sin u d d, Q L d ni L L e cúbicos | **Mal, por la regla vieja de los estados invariantes, no por el signo**: tiene un u d d y cuatro Q L d cúbicos, ningún L L e cúbico y dos L L e con un vev. Las cúbicas exactas del motor los dan distintos de cero | **corregir** |

Superadas en parte: R6994 por R7307 (exacta para seis parejas de Higgs) y R7210; R6995, a órdenes altos, por R7370, que da un conjunto completo de B8CDD4279DA2 sin pedir el protón.
R6974 estaba clasificada como «no puede cambiar». El título sigue (conjunto de 31 vevs con todas las masas), pero los órdenes de sus pares L sí cambian, de 4, 5, 6 a 4, 4, 5. La clasificación por lectura no era exacta ahí.

De R6977 no se sigue un vacío: es una condición necesaria, hallada con un solver en coma flotante. En ese conjunto las Yukawas quedan en rango (1, 0, 1), y no pasan de (2, 2, 1) a ningún orden.

## 3. Etiquetas que no dependen de la máquina

El número de una componente oculta lo pone la descomposición numérica, y cambia de un ordenador a otro. La etiqueta nueva es: sector, momento derecho, `P_R` y las 22 cargas, más un contador para los repetidos. `stable_labels.py` tiene dos modos: `labels` da las etiquetas y `convert` traduce un conjunto guardado.

| | conjuntos |
|---|---|
| Nombres iguales a los guardados (control) | 50 |
| Nombres que cambian | 22 |
| Sin identificar | 0 |

El certificado guardado (qué productos existen) fija el multiplete de cada vev en los 72. La prueba no es vacía: 2712 de los 3568 vevs tenían más de un multiplete candidato. Dentro del multiplete queda una libertad, las reflexiones del grupo oculto, que no cambian la física; en 52 y 77 ni siquiera esa.

## 4. Muestra de las 433 entradas leídas y no repetidas

Orden aleatorio con semilla 20261227. Se toman las 12 primeras no superadas y baratas. **Se saltaron diez**: R7619 y R7602 por superadas; R6946 y R7144 por necesitar programas que no están en el árbol; R7240, R7525, R7200, R7454, R7838 y R7845 por caras. La muestra es de las baratas, no de todas.

| ID | qué se repitió con los dos signos | veredicto |
|---|---|---|
| R7252, R7566 | Tabla de términos de M3, clase 18: solo se van 22 términos falsos de QQQL y uude | siguen |
| R7655, R7674, R7901 | Tabla de M1: se van 425 términos falsos de QQQL y uude; W, masas y Yukawas idénticas | siguen |
| R7261 | Los 20 contenidos con Z₃: 17 sin grupo oculto, igual que lo guardado | sigue |
| R7372 | Los 72 conjuntos | sigue |
| R7452 | Los siete términos de grado 9 | sigue |
| R7522 | Los caracteres de M1: idénticos | sigue |
| R6842 | Contenido 51, conjunto de 39 vevs: idéntico | sigue |
| R7860 | Las 56 paridades de M11 | sigue |
| R7874 | Rangos de F en M11: idénticos | sigue |

Para R7655, R7566, R7674, R7901 y R7252 se compararon las tablas de las que dependen, no se repitieron los paseos ni los ceros. Como la tabla de W, masas y Yukawas no cambia, el resultado no puede cambiar por el signo.

Además, los 433 se revisaron con un programa que sigue las importaciones y los contenidos nombrados: 154 y 99 nombran un contenido con multipletes afectados, 8 solo contenidos limpios, 31 contenidos fuera de la tabla y 141 ninguno. Es decir, el argumento «no llama a los tensores» no basta por sí solo: todos citan algún programa encadenado con ellos.

## 5. El segundo código

`a2cubed_51_check_rules.py` proyectaba los productos sobre el grupo oculto y dejaba fuera el color y el isospín débil. Si dos patas cargadas salen de un mismo multiplete, conservaba también el término de la simetría equivocada. Ahora proyecta sobre el grupo entero (`SM_EXCHANGE=old` devuelve lo de antes). Con el arreglo coincide con el primer código en los casos cruzados: C4FEBEC13A70 (L L e, dos vevs) y EE9FA312E5A0 (L L e y u d d, tres vevs).

| contenido | términos falsos |
|---|---|
| C4FEBEC13A70, L L e con dos vevs | 6 de 18 |
| M2, u d d | 4 de 12 |
| 36ABA3070535, u d d con tres vevs | 3 de 3 |
| M4, L L e con tres vevs | 2 de 2; en sus dos clases buenas, 4 a seis vevs, ninguno en la matriz de leptones ligeros |
| M3, clase 18, L L e hasta seis vevs | 204 de 204; ninguno es una masa de leptón ligero |
| M1, carácter 39, hasta seis vevs | 0 |

Matrices de H L y Q: ningún término falso. Este defecto añadía acoplos que violan número bariónico o leptónico; quitarlos solo puede mejorar al protón. R7640 y R7646 se comprobaron con ese código: las cotas a ocho vevs de los cuatro contenidos de R7646 salen idénticas con el código viejo y el corregido (19 caracteres). Para 36ABA3070535, C4FEBEC13A70 y FC476E787E1E siguen sin decidir, como antes, por el límite de tamaño.

## Qué se calculó y qué se supone

- Calculado: las reglas de selección (cargas, momento derecho, regla N, reflexiones de los planos, grupo oculto con su signo), D = 0 exacto donde se dice, y rangos posibles.
- Supuesto: coeficientes genéricos (no nulos si las reglas lo permiten). «Tiene masa» significa «la masa está permitida».
- Los «imposible» y «posible» de los programas enteros salen de HiGHS, sin certificado. Los de árbol son aritmética entera.
- Un solo autor para los dos códigos.

## Títulos propuestos (en inglés)

| ID | título | estado |
|---|---|---|
| R8180 | With one eaten pair for each broken vector and its conjugate, 67 of the 72 stored sets of R7370 stay complete; 52, 64, 77, 51F24FDA066A and BD376B8C326D lose one lepton pair or rank, but another set is complete, so all 72 contents keep one | numerical |
| R8181 | With right-momentum conservation and rule N, 64 of the 72 stored sets stay complete, and 68 contents have a complete set; for 52, C4FEBEC13A70, A3A0047BA838 and 07470AADEA6B none was found | numerical |
| R8182 | In 2AD64AE1B09D a D-flat set of 32 vevs with mu forbidden at every order gives every extra pair a mass and leaves no F equation with a single term up to six vevs; its Yukawa ranks are at most (2, 2, 1) | numerical |
| R8183 | Ten of the thirteen records at risk from the exchange sign keep their statement; R6977 loses its second half because of the sign, and R7313 and R7486 are wrong for other reasons | numerical |
| R8184 | E7640B694C90 has one cubic udd and four cubic QLd allowed by all selection rules and non-zero in the exact cubics, no cubic LLe and two LLe with one vev | numerical |
| R8185 | The 72 stored sets of R7370 are identified by labels that do not depend on the machine; the multiplet of every vev is forced and only hidden reflections are left | numerical |
| R8186 | The second code kept terms of the wrong symmetry when two legs charged under colour or weak isospin share one hidden multiplet; corrected, it agrees with the first code in the cases compared | numerical |
| R8187 | In M1, M3 and M4 those false terms touch no mass matrix and no light Yukawa entry up to six vevs | numerical |
| R8188 | A random sample of 12 of the 433 records judged unaffected by reading: all 12 hold | numerical |
| R8189 | The joint programme of R7313, taken to six vevs in every condition, no longer excludes 28873897220C (character 1) nor 20C9CC39830A (character 16); F7127FEAD9A5, 292168F02B02 and 5408EEF5DD3F stay excluded in the characters looked at | numerical |

En el registro, M1, M3 y M4 deben ir con su código.

## Correcciones propuestas al registro

- **R7313**: quitar 28873897220C y 20C9CC39830A de los que fallan; remite a R8189.
- **R7370, R7371, R7893, R7895**: los números de la sección 1, con dependencia de R8180 y R8181.
- **R6977**: quitar la segunda mitad del título; remite a R8182.
- **R7486**: sustituir «no cubic udd, QLd or LLe» por lo de R8184. La parte de FB6C0481D80E no se ha tocado.
- **R6979**: nota: con el signo correcto μ aparece hasta seis vevs en los conjuntos 1, 2 y 11, también en el de cuatro copias.
- **R6974**: nota: órdenes de L 4, 4, 5.
- **R6903, R6904, R6906, R6973, R6975, R6978, R6994, R6995, R7260**: quitar «AT RISK, not repeated» y poner «repetida, sigue (R8183)».
- **R6994, R6995**: además, la nota de la regla I puede cerrarse: se han repetido con la regla exacta.
- **R7640**: nota: la regla era exacta solo para el grupo oculto (R8186).

## Lo que no se ha hecho

- Repetir los paseos y ceros de R7655, R7566, R7674, R7901 y R7252: solo se compararon sus tablas.
- Las cotas a ocho vevs de 36ABA3070535, C4FEBEC13A70 y FC476E787E1E, sin decidir por tamaño.
- Reanalizar las entradas caras de la muestra (sección 4).
- Volver a pasear los vacíos guardados con el segundo código corregido. Los de M1, M3 y M4 no lo necesitan para masas; los recuentos de protón de C4FEBEC13A70, EE9FA312E5A0, 36ABA3070535 y M2, sí.

## Estado de los modelos

Para el mapa: 28873897220C y 20C9CC39830A pasan de apartados a **abiertos** (paridad de materia, dos copias elegidas; nada los excluye hasta seis vevs, pero no hay vacío). 2AD64AE1B09D sigue **en reserva**, con una objeción menos. E7640B694C90: la paridad no se ha buscado de nuevo; con u d d y Q L d cúbicos el protón no está protegido por las reglas. Sin cambios en M1 a M12.

## Siguiente paso

Repetir con el segundo código corregido los recuentos de protón (u d d, Q L d, L L e) de C4FEBEC13A70, EE9FA312E5A0, 36ABA3070535 y M2, y pasar 28873897220C (carácter 1) y 20C9CC39830A (carácter 16) por el programa de vacíos a grado 6.
