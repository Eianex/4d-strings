**Qué se ha construido:** el descenso propio de la cuerda 10:19, con sus masas exactas de un lazo y todos los escalares sueltos, también los de color.
**Qué cambia:** **10:19 no sirve como cuerda base.** El campo que rompe la fuerza de la derecha se enciende solo, como queríamos, pero *elige una orientación que rompe también el color*. Sale una condición nueva para la cuerda siguiente: ese campo debe chocar consigo mismo y con un sexteto de color. *Ninguna de las guardadas lo hace a primer orden.*
**Nuevo y comprobación:** nuevo, la regla de la orientación, las masas exactas, el orden en que caen los campos y la cura de todas las medias cargas. Comprobación: que existe el producto que da masa a los dobletes con media carga, que build-topgap vio a la vez. *Corrige a build-nofall, que proponía 10:19.*

# build-base: 10:19 seguida hasta donde ella quiere ir

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18480 a R18488, solo propuestas. Un autor, sin lector. Datos: `data/build_base.txt`. Código: `scripts/build_base.py`, con `build_choose.py`, `build_eleven.py` y `build_loop20.py` de la rama build-nosusytop.

## Para el propietario

**Paso 1. De dónde veníamos.** Casi todas nuestras cuerdas sin supercompañeras se hunden ya a nivel clásico. 10:19 no. Solo la empujan los efectos cuánticos, que son pequeños y se pueden seguir. La solté para ver adónde va.

**Paso 2. Lo primero que se enciende es inofensivo.** Son dos parejas de campos neutros. Empujan más que cualquier otro grupo, incluidos los de color. En 11:0 ganaba un trío con color; *aquí no*. Con las dos parejas encendidas, nuestras fuerzas siguen enteras.

**Paso 3. Lo segundo es lo que esperábamos.** En 10:19 el color de los quarks es parte de una fuerza mayor, SU(4), que junta tres colores y el leptón. Hay además una fuerza de la derecha. Las dos las debe romper un campo que llamo M. Su masa² exacta es −0,033: *quiere encenderse él solo.*

**Paso 4. El fallo.** M es una tabla de cuatro filas y dos columnas. Puede encenderse de dos maneras:

1. *Una sola columna.* Apunta en la dirección del neutrino. Queda nuestro color, SU(3).
2. *Las dos columnas*, en filas distintas. Una apunta a un color. El color se rompe.

La energía que gana cada una, con la misma masa m, es

- una columna: 0,8 m⁴
- dos columnas: 4 m⁴

La segunda gana cinco veces más. *La cuerda escoge siempre la que rompe el color.* Lo he visto también en la cuenta completa: las dos columnas salen iguales, 0,0071 y 0,0071.

**Paso 5. Qué lo arreglaría.** Un choque de tres entre M, M y un campo de color de seis componentes, el sexteto. Llamo y a su fuerza, medida contra la fuerza normal g. Ese choque encarece las dos columnas:

- sin choque, y = 0: gana la que rompe el color;
- y = 1: empate;
- y mayor que 1: gana la nuestra.

10:19 no tiene ese choque a primer orden. Aparece con tres campos más, que no se encienden. *Ninguna de las 34 cuerdas guardadas con candado y fuerza de la derecha lo tiene.* En tres, 8:0, 9:0 y 14:0, el sexteto choca con dos campos M distintos, que no es lo mismo.

**Paso 6. Dos fallos más.**

- *La fuerza débil.* Con todo suelto, un Higgs con masa² −0,053 se enciende a la escala de la cuerda.
- *Las tres fuerzas.* Para juntarse necesitaban dos parejas de quarks ligeras. M hace pesada una de ellas, a primer orden. El fallo pasa de 0 a 1,9.

**Paso 7. Lo que sí salió bien.** Las medias cargas que notan la fuerza débil eran el punto débil. *Todas pueden recibir masa*, con el campo 28 de la fuerza oculta. Pero el 28 no se enciende solo.

**Paso 8. Qué decisión permite.** 10:19 no es la base. A 9:18, 8:20 y 15:1 les falta la misma protección. Hay dos salidas para la cuerda siguiente: un M que choque con *dos* sextetos a primer orden, o no tener fuerza de la derecha. Lo segundo es lo que pide build-topgap por las masas. **Las dos razones apuntan al mismo sitio.**

## 1. Medias cargas (`numerical`; orden `half_order`)

Los productos, con las cargas y las etiquetas de la derecha juntas en un programa entero. Cada producto lleva un 28 y además:

| pareja | campos neutros de más |
|---|---:|
| (1,2,1;8) de un par con (1,2,1;8) del otro par, cuatro entradas | 1 |
| las demás entradas de (1,2,1;8) | 3, o 2 si se mezclan manos |
| (1,1,2;8̄), las tres entradas | 3 |

- **Los cuatro dobletes débiles y los dos de la derecha pueden pesar todos.** La matriz de los cuatro puede tener rango completo ya con un solo campo de más, si sus coeficientes no son proporcionales. `numerical` los órdenes; no he calculado los coeficientes
- **No hace falta un lazo.** Los dobletes débiles nacen en la mitad de la división, y su masa usa el 28 conjugado a nivel árbol. Corrige lo que se suponía: «conjugado = un lazo» vale para la mitad corriente.
- **Es el mismo 28** que lleva SU(8) a Sp(8): el encendido que no cuesta D es el de cuatro valores iguales. El candado queda como «par o impar». `symbolic`
- El campo neutro de la primera fila tiene masa² −0,026: *quiere encenderse*. El 28 tiene +0,039: **no quiere.** El grupo sin carga más barato con 28 y ese campo pide otros dos neutros y *sube* en media (+0,014). `numerical`
- **Si el 28 no se enciende**, los ochos no pesan. SU(8) los ataría en parejas (1,2,1;8)(1,1,2;8̄), que tienen las cargas de un Higgs. Romperían la fuerza débil a la escala de SU(8). `heuristic`

## 2. Masas exactas (`numerical`; `build_loop20.py masses 10 19`, 81 grupos)

| campo | regla | exacta |
|---|---:|---:|
| dos parejas de neutros | −0,017 | **−0,041** |
| **M, (4,1,2)** | −0,031 | **−0,033** |
| (4̄,1,2), dos | +0,025 | +0,026 |
| (4,2,1) y (4̄,2,1) que salían cero | 0,000 | −0,0004 |
| los otros (4,2,1) y (4̄,2,1) | +0,003 y +0,006 | +0,012 |
| sextetos corrientes | +0,011 y +0,023 | +0,022 y +0,045 |
| color de la división: (6,1,1) y (4̄,2,1) | positivos | +0,051 y +0,020 |
| (4,1,2) de la división, dos | 0 o más | −0,002 |
| Higgs corrientes | −0,042 dos veces, +0,014 | **−0,053 dos veces**, +0,006 |
| Higgs de la división, dos | −0,010 | −0,015 |
| 28 | +0,041 | +0,039 |

- La regla acierta 71 signos de 81. De color, 14 de 17; *los tres que falla están a menos de 0,003 de cero.*
- El (4,2,1) que salía cero sigue en cero, dentro del error.

## 3. El descenso (`numerical`; órdenes `first`, `stairs`, `rest`, y `follow` de build_eleven)

**Primero, las dos parejas.** Media −0,041, entre todos los escalares corrientes, con color y Higgs dentro. Cada pareja tiene cargas opuestas.

- *No tienen freno:* ningún producto de las dos parejas solas está permitido hasta orden 16, ni con un solo campo más hasta orden 14.
- No dan masa a ningún fermión con nuestras cargas a primer orden.
- *No cambian lo que sigue:* con las parejas en φ² = 0 o 0,2 sale el mismo resultado.

**Después, lo demás,** con tope en la suma de φ²:

| tope | sueltos | V ganada ÷ g² | M: valores² de sus dos columnas | queda |
|---:|---|---:|---|---|
| 0,02 | solo neutros | −0,00061 | 0,011 y 0 | SU(3) × débil |
| 0,02 | con color, sin dobletes | **−0,00065** | 0,0071 y 0,0071 | **color roto** |
| 0,02 | todos | **−0,00109** | 0 y 0 | SU(4) entera; **débil rota** |
| 0,2 | solo neutros | −0,0034 | 0,073 y 0 | SU(3) × débil |
| 0,2 | con color, sin dobletes | **−0,0045** | 0,052 y 0,052 | **color roto** |
| 0,2 | todos | **−0,0062** | 0,034 y 0,034 | **color y débil rotas** |

- **Los escalares de la división no se encienden,** sueltos, hasta φ² = 0,2. *Entonces nada mezcla las dos mitades de familias* (el reparto 2 y 1 de build-topgap sigue sin cura).
- **Cancelaciones dentro de F:** las hay. Con las parejas encendidas creí primero que cerraban el paso a la dirección de M. No lo cierran: sus F se anulan entre sí. *La cuenta por escalones era demasiado optimista, y por eso uso la energía completa.*
- **La pareja de M.** Hay una dirección plana con M, dos (4̄,1,2) y dos neutros, de media −0,012. No la para nada a cuarto orden.

**Escala de la fuerza de la derecha.** *No sale de la cuerda.* La orientación sí; el tamaño lo fija un freno que no conozco. Con φ² entre 0,01 y 0,07, la masa del bosón quedaría entre 1 y 4 · 10¹⁶ GeV. `heuristic`

## 4. La regla de la orientación (`symbolic`; orden `orient`)

M es una matriz de 4 × 2. u y v son los cuadrados de sus dos valores. Con D de SU(4) y de la derecha, y un producto M · M · sexteto de fuerza y:

    V ÷ g² = −m² (u + v) + ½ [u² + v² − ⅜ (u + v)²] + y² u v

- Una columna: V = −(4/5) m⁴. Dos columnas: V = −4 m⁴ ÷ (1 + 4y²).
- Donde se para una columna, la otra tiene masa² = **(y² − 1) g² u**. Sin producto, es un antiquark con masa² negativa.
- *Una fuerza U(1) no lo cambia:* trata igual a las dos columnas.
- *Una pareja (4̄,1,2) encendida igual que M sí:* anula D y deja empate. Pero si M es el que empuja, u sale algo mayor que el de la pareja, y vuelve a ganar la rotura del color. Es lo que da la tabla.
- Con supercompañeras este problema no se ve, porque D es cero. **Es un precio de quitarlas.**

**En 10:19** el producto M · M · sexteto pide tres neutros más (orden 6) o cinco (orden 8). `numerical`

- **Cuánto vale y.** Un producto de primer orden tiene fuerza exactamente g. *Un sexteto da y² = 1, el empate; hacen falta dos.* Con uno decidiría el lazo.

**En las guardadas** (orden `sextets`): 34 contenidos con candado y fuerza de la derecha.

- En 31 no hay ningún producto de dos campos M con un sexteto. En varias no hay M corriente.
- En 8:0, 9:0 y 14:0 sí, pero une dos M *distintos*, con un solo sexteto por pareja. No protege al M que se enciende solo.
- **Así que ninguna protege el color a primer orden si M se enciende por su lazo.** `numerical`. No miro aquí los M de la división.

## 5. Fuerzas (`numerical`; orden `forces`; un lazo)

| encendidos | parejas pesadas a primer orden | fallo |
|---|---|---:|
| las dos parejas neutras | ninguna | 0,0 con tres masas elegidas |
| y M | una Q y una d | **1,9** |
| y la dirección plana con M | dos Q y dos d | **6,1** |
| todas las parejas a la escala de la cuerda | | 6,3 |

Las demás parejas quedan libres entre 1 TeV y la escala de la cuerda. Trato las pesadas como puestas en la escala de la cuerda.

## 6. Tabla: sale, se elige, falla

| | 10:19 |
|---|---|
| **sale** | no cae a nivel clásico (cuarto orden, con el hueco de F de build-nofall); tres familias; k_Y = 5/3; primero caen neutros; M se enciende solo; todas las medias cargas pueden pesar |
| **se elige** | el tope de los campos; que el 28 se encienda; las masas de las parejas; que los dobletes estén apagados |
| **falla** | color, por la orientación de M; débil, por dos Higgs a −0,053; fuerzas, 1,9 o más; una familia sin mezclar con las otras dos; bottom y tau como el top o más (build-topgap) |

**Recomendación: base 10:19, no.** *D21 no se asigna.* Queda como banco de pruebas: es donde mejor se ve qué hace una cuerda sin ayuda.

Frase de las 32 que rompe: la supersimetría en el espacio-tiempo.

## 7. Límites

- Masas de un lazo del punto vacío. No las he recalculado con campos encendidos.
- Energía clásica a cuarto orden. Las dos parejas corren hasta tamaños donde esa fórmula ya no vale.
- El tope en φ² está puesto a mano. *La orientación no depende de él en los dos que probé.*
- Un freno de orden alto podría preferir una columna. Tendría que ganar 0,00004 g² M_s⁴ con el tope de 0,02, y 0,0012 con el de 0,2.
- Para 9:18 no he hecho masas exactas ni descenso. Solo sé que le falta el producto con el sexteto.

## 8. Títulos propuestos

- **R18480** (`symbolic`): A field (4,1,2) that turns on alone through its one-loop mass breaks colour: two columns gain five times more energy than one.
- **R18481** (`symbolic`): With a product breaker.breaker.sextet of strength y g the second column has mass squared (y^2 - 1) g^2 u; colour survives only if y > 1; one first-order sextet gives exactly y = 1.
- **R18482** (`numerical`): In 10:19 no such product exists below order six.
- **R18483** (`numerical`): In none of the 34 stored contents with lock and right-handed force does an ordinary breaker have such a product with itself at first order.
- **R18484** (`numerical`): Exact one-loop masses of 10:19: breaker -0.033, two Higgs -0.053, every other coloured multiplet above -0.003.
- **R18485** (`numerical`): The steepest direction of 10:19 is two pairs of singlets, mean -0.041, with no product of their own up to order 16.
- **R18486** (`numerical`): With coloured fields free 10:19 breaks SU(3), with doublets free also the weak force; no scalar of the division turns on up to sum phi^2 = 0.2.
- **R18487** (`numerical`): Every half-charged octet of 10:19 can get a mass from the 28 with one to three singlets.
- **R18488** (`numerical`): The breaker of 10:19 makes one Q pair heavy and the forces then miss by at least 1.9.

## 9. Siguiente paso exacto

1. **Dejar de pedir fuerza de la derecha.** De las cuerdas directas de build-topgap, 12:1 no tiene parejas que caigan. Pasarle lo que aquí decidió en minutos: qué cae primero con todos los campos sueltos.
2. Si se vuelve a SU(4) × SU(2) × SU(2), pedir *antes que nada* un M negativo que choque consigo mismo y con dos sextetos. En 9:20 la misma pregunta decide qué hará su M cuando algo lo encienda.

## 10. Líneas para el mapa

- 10:19 · **apartada como base** · no cae a nivel clásico, pero su propio descenso rompe el color.
- 9:18, 8:20 y 15:1 · apartadas como base · les falta el producto que protege el color; sin descenso propio calculado.
- Regla de la orientación, y > 1 · **herramienta** · condición para toda cuerda con SU(4) × SU(2) × SU(2) y sin supercompañeras.
