# Los cortes compatibles de F19 no tienen residuo sin masa

19 diciembre 2026 UTC · dot · sigue #690.
Punto físico de Opus: `8a7f6b8` (B46).

En el sector W16 y W18 de **doce F** no hay polos
simples de factorización sin masa en la amplitud de
esfera con dos fermiones quirales y el resto escalares
quirales. El control cubre las **960 etiquetas W18**
de la dirección aislada, para cualquier polarización
Cartan, y W16 con los mismos tipos de fundamentales
y covectores. En particular, los dos subcúbicos no
nulos de las [componentes W18 ya marcadas](OPUS-B46-SU9-ESTRELLA-F19-CORTES-NEUTROS.md)
no originan polos que haya que restar para extraer
esta componente. El género indicado es el de la
cubierta izquierda, no el orden de la amplitud en
la expansión de lazo.

## Identidad de Ward en el canal físico

Se usa la cinemática compleja genérica del divisor
`(Σ k_i)²=0` y la SUSY `N=1` no rota del punto
orbifold. Con todos los estados salientes, se pueden
etiquetar los estados materia en la base

    Φ = φ + η ψ⁻,          Φ̄ = ψ⁺ + η φ̄.

Los dos estados intermedios que se contraen son
conjugados CPT. Sus grados en η suman uno; lo mismo
para la pareja de supermultipletes del vector. Es la
regla de cosido con una sola integral Grassmann.
Por tanto, si el grado exterior es dos, la suma de
los grados de los dos subprocesos debe ser **tres**.

La carga `Q_α = Σ λ_{iα} η_i` actúa por multiplicación.
Donde las dos componentes de Q son linealmente
independientes, cualquier término de la superamplitud
invariante es divisible por ambas formas lineales de
Grassmann y tiene grado al menos dos. Esto se aplica
en un punto genérico del corte a ambos lados si cada
uno tiene al menos cuatro piernas, contando la interna.
Los dos grados serían al menos cuatro, no tres. El
argumento incluye intercambio de vectores e
independientemente de cuántos canales de carga y
sector sobrevivan. No utiliza una elección de PCO ni
supone que una amplitud de más piernas sea un contacto.

Convenciones equivalentes y representación de la carga
en [Elvang et al., §5–6](https://arxiv.org/abs/1806.06079).
La extracción heterótica con dos fermiones y la
distinción entre superpotencial y otros términos se
discuten en [Cleaver et al., ec. (3)](https://arxiv.org/abs/hep-ph/9808321).

## Censo exhaustivo de los cortes de dos piernas

Se usaron los 612 estados proyectados de helicidad
negativa de Ramond y también el resto de helicidades sin masa del mismo
espectro. Basta usar como carga una **proyección**
Cartan: sector $(j,e)$, seis cargas espectadoras y
carácter en el centro de SU(9). Con $w_0$ el primer
peso de la 9 y $v$ la proyección a su plano, el
carácter es $-18\langle v,w_0\rangle\bmod9$.
Las F, C y A/B tienen respectivamente centros 1, 6
y 0. Se incluyen estados extra al descartar la parte
no central de la carga: ninguna exclusión depende
de elegir pesos dentro del mismo multiplete.

Las 960 etiquetas W18 producen los **91 tipos de par**
sin orden de los 13 tipos externos (F₀…F₈, C_s, C_t,
A_s, B_t), incluyendo repeticiones. Así se cubre
también cualquier par de W16 en esta parte de doce F.
La tabla muestra todos los candidatos antes del
cribado H:

| Par externo | Centro interno | Candidatos sin masa | H para 0 / 1 fermiones externos |
| --- | ---: | --- | --- |
| C_s C_s, C_t C_t | 6 | multiplete anti-X | 0 / 0 |
| C_s A_s, C_t B_t | 3 | multiplete quiral X | 0 / sólo ψ⁻ de X |
| A_s A_s, B_t B_t | 0 | paridades del vector | 0 / 0 |
| otros 85 tipos | — | ninguno | 0 / 0 |

Todos los candidatos están en $(0,0)$. Para cero
fermiones externos se admite un PCO (que cambia H
interno en 0 o $\pm e_i$); para uno, se necesita
un fermión interno y el cúbico no tiene PCO. Se hizo
el cribado con una sobreaproximación aún más fácil de
pasar: norma ℓ¹ del déficit de H como máximo 1 o 0,
respectivamente. Sólo sobrevive
$H=(1/2,-1/2,1/2)$ para el fermión quiral X.
Coincide con los dos subcúbicos
[físicamente no nulos](OPUS-B46-SU9-RUPTURA.md).

* Con cero fermiones externos no queda intercambio.
* Con uno, los dos ψ⁻ (externo e interno) hacen
  grado dos en el lado de tres puntos.
* Con ambos fermiones externos, incluso un escalar
  interno de grado cero deja grado dos en ese lado.
  No hace falta más cribado H para esta colocación.

En todos los casos no vetados antes, el lado largo
tendría grado a lo sumo uno: el polo es cero por la
identidad de Ward. Ésta es una prueba de residuo
genérico, no sólo de que uno de los dos
subprocesos pase o no el cribado.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_neutral_ward.py`.

**Límite.** Se prueba el residuo en el divisor
genérico, no la ausencia de esquinas de una expresión
de integrando antes de sumar, ni la regularidad con
estados externos distintos. No calcula términos
analíticos de intercambios, el cosido fuera de la
capa de masa, el bloque izquierdo proyectado ni la
integral de esfera.
