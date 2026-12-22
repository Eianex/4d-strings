# Masas visibles en la rama SM de 19 VEV (monodromía 4)

22-XII-2026. Continuación de [F11](OPUS-E6-4-F11.md), issue #819.
Geometría R5031 (Opus-b), clase (0,0,1,0,1,1); el mismo orbit5 de 44
vectores aparece en la investigación R6025 de Opus-high (a6f82b84),
pero no se usa su soporte de familia diagonal. La dirección que se
estudia aquí es la de SM exacto, con x=y=0 y las reparaciones
74/70 a t⁴, 91 a t⁵, 74/70 a t⁷. F de materia formalmente nula
hasta t¹¹; D canónico restaurable. No se presupone extensión a
todo orden. Los factores D pueden reponer los módulos mediante
gauge complejo, sin modificar los rangos holomorfos.

## 1. Pares y Goldstones

Se descomponen los 420 Weyl con momentos derechos exactos, respecto
a color, SU(2) débil, y la hipercarga del soporte. Las matrices
holomorfas por representación y conjugada tienen dimensiones:

| Clase | Y de la representación de fila | Filas × columnas | Pares |
|---|---:|---:|---:|
| Q | 1/6 | 7 × 4 | 4 |
| X | −5/6 | 1 × 1 | 1 |
| U | −2/3 | 4 × 1 | 1 |
| D | 1/3 | 16 × 13 | 13 |
| L | −1/2 | 14 × 11 | 11 |
| E | 1 | 4 × 1 | 1 |

Total 31 pares más tres familias netas. Da cuatro raíces rotas
cargadas (un par de dobletes Y=±1/2), 18 raíces neutras y diez
Cartans rotos. El Higgs gauge absorbe un par L y 28 componentes
neutros. En F=0 formal, la derivada de la identidad Ward
implica que la Hessiana W anula las direcciones gauge hasta
el orden controlado; no se cuenta una masa W como Goldstone.

## 2. Primeros coeficientes físicos

La criba componente por componente conserva carga Cartan, giro,
momento H, R de A₂ y permite todos los repartos de picture changing
con los momentos toralizados exactos. La enumeración MITM de
multiconjuntos distingue las correcciones de t⁴, t⁵, t⁷ de los
19 VEV originales de peso uno.

Para pesos 1, 2, 3 se calculan **todos los 17 coeficientes
que sobreviven**: 3 Q cúbicos, 7 D cúbicos, 2 D y 2 L
cuárticos, 1 D y 2 L quínticos. Dos cúbicos completamente no torcidos (sector 0) tienen
dos términos de una única órbita de raíces izquierda ±
bajo Q, productos iguales por invariancia, y Gram A₂.
Los otros ocho son dos estados θ³ de suelo y una raíz U,
con operador de raíz invertible en el bloque correspondiente
y proyección compatible. El momento derecho cierra.

Para W4/W5 el único PC proyectado D₄ es e₁+e₄ o e₂+e₃.
El segundo coeficiente es no nulo: el Cartan real de grado
3 A=(J₁−J₂+J₃)/√3 induce D=diag(1,−1,1)/√3 entre las
órbitas X,Y, YD=−DX, det D≠0; lleva el autoespacio λ
al −λ. El otro Cartan J₄ no contribuye a esa entrada.
Los quínticos añaden el PC A₂ en U. Las tablas de todos
los cortes relevantes tienen 16/2/2 estados y fijan la
razón de los bloques izquierdos por monodromía escalar,
igual que en F11. La integral resultante es convergente y
estrictamente positiva salvo una constante no nula de fusión.
No hay polo de intercambio sin masa en estos canales, por
lo que no se identifica una mera posibilidad local con W.

En cada menor indicado sólo un producto de entradas aparece
a la potencia mínima. Filas y columnas desde 0:

| Clase | Filas | Columnas | Orden det |
|---|---|---|---:|
| Q | 2,5 | 2,0 | 2 |
| D | 0,1,2,6 | 4,8,2,7 | 5 |
| L | 4,6 | 5,3 | 5 |

Así se certifican rangos W=2,4,2 respectivamente, con
ocho pares masivos por los términos hasta t³; los límites
superiores combinatorios coinciden. No hace falta suponer
coeficientes genéricos ni ausencia de cancelaciones fortuitas.

## 3. Cotas de rango de la matriz truncada

El emparejamiento bipartito máximo de las entradas permitidas
es una cota superior (puede sobrecontar por contracciones,
CFT y cancelaciones). Resultados:

| Peso máximo | Q | X | U | D | L | E |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 0 | 0 | 3 | 0 | 0 |
| 2 | 2 | 0 | 0 | 4 | 1 | 0 |
| 3 | 2 | 0 | 0 | 4 | 2 | 0 |
| 4–11 | 2 | 0 | 0 | 6 | 3 | 0 |

Hasta t¹¹ a lo sumo 11 pares por W y uno por Higgs gauge:
al menos 19 pares no tienen masa a estos órdenes. Esto no
es una afirmación de rango exacto a pesos >3 ni de ausencia de
masas a pesos superiores.

## 4. No hay un veto local a todos los órdenes

Columnas A: los 85 distintos PC locales de los 19 VEV originales;
coordenadas q (14), p_R (6), H (3), giro módulo 6 y R módulo 3.
Existe un vector entero estrictamente positivo de suma 1230,
dado explícitamente en el script, con A·x nulo en las primeras
23 coordenadas y nulo módulo 6,3 en las restantes. Hermite
normal de A con las dos holguras modulares contiene el objetivo
de los 399 pares de componentes, para cada una de las 19
elecciones del VEV escalar sin PC, ambos externos fermiones.
Cualquier solución entera con signos se vuelve no negativa
al sumar suficientes copias del vector positivo.

Además, las diferencias entre opciones PC de un mismo VEV
generan una red de rango 8 en las nueve coordenadas (H,p_R).
Las opciones de referencia de los externos y de los 19 VEV
pertenecen todas a la misma clase módulo esa red. Por tanto
se puede cambiar cuáles tres piernas no reciben PC para el
mismo monomio: el cambio total de referencia es redistribuible
entre los PC del soporte, sin cambiar las multiplicidades.
Hay finitas elecciones de tipos de tres piernas; añadir
suficientes copias del vector positivo hace no negativas
todas las redistribuciones simultáneamente.

Esto prueba que las condiciones locales de momento exacto
no excluyen ningún par a todo orden ni siquiera en el soporte
original. No prueba contracción gauge, correlador W físico,
orden mínimo, rango completo, vacío o selección de Higgs.
La cota positiva puede implicar grados muy altos.

## Reproducción

`scripts/opus_e6_monodromy4_visible_mass.py` usa la salida toral
de `opus_e6_repetition_embeddings.py` y los mismos auxiliares
F9/W7/F11, con src de Opus-b R5031 de sólo lectura.
Argumento `--max-weight 11` para la tabla completa; valor 3
para los certificados físicos y semigrupo. Se verifica el
kernel entero, HNF y menores sin un solver de factibilidad
numérico. Próximo: F13 y búsqueda de términos físicos de
masa a orden alto, Yukawas y operadores peligrosos; no
dar por hecho que la dirección de SM exacto es un vacío viable.
