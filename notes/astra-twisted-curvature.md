# La masa transversal en ocho dimensiones

## R2421 · Derivación simbólica condicionada al núcleo de origin-19

Tomamos de ede8990b la representación de dos inserciones por un recubrimiento
triple, sus bloques y la identificación de una masa común para 243 escalares.
La energía de vacío constante de R2415 a lo largo de los campos neutros
permite que cambie esta masa transversal. Calculamos el coeficiente de
t² en la masa al cuadrado, la mitad de su segunda derivada. El parámetro t
es la rapidez del cambio de plano de origin-19. No se asignan unidades físicas.

En el punto SU(3)⁹ escribimos A y B para las semilongitudes cuadráticas
izquierda y derecha. Para sumar sin redondear usamos grados 3A y 3B.
Si T y C cuentan el hexágono A₂ y su clase trasladada por un peso
fundamental, las tres copias pegadas diagonalmente dan E = T³ + 2C³
y la clase desplazada H = 3TC² (los tres órdenes cíclicos de 0,+,−).
El código exterior ternario con palabras (a,b,a+b,a−b) tiene ocho
palabras no nulas, todas de peso tres. Dos tienen última letra nula.
Así la suma de multiplicidades es
(E³ + 2H³) ⊗ T + 6EH² ⊗ C, con el último factor derecho.

Sea X la proyección compleja izquierda unitaria elegida e Y el vector
derecho. El cambio Y → cosh(t)Y + sinh(t)X incrementa A y B por igual.
Su incremento es t Re(X Y*) + t² (|X|²+|Y|²)/2 a segundo orden.
Dentro de cada capa las reflexiones de cada E₆ preservan las clases,
eliminan términos cruzados y hacen escalar la covarianza en cada bloque
irreducible. Las multiplicidades son simétricas en los tres bloques.
Así la media de |X|² es 2A/9 en cualquiera de las nueve direcciones
complejas normalizadas. La rotación derecha de 120 grados conserva cada
clase, anula la media lineal y da media cuadrática de Re(X Y*) igual a 2AB/9.

Para x el módulo reducido, sea P(B) el conjugado de c₀ + 2Bc₁ + 4B²c₂,
y d = −4π Im(x). Conservando el prefactor U y la exponencial original
exp[2πi(xA−x*B)], se reemplaza P por

    (A/9+B)(P′+dP) + (AB/9)(P″+2dP′+d²P).

Las primas derivan respecto de B. El origen desaparece capa a capa.
En las imágenes con polo, a módulo exterior fijo, la potencia local
|z|^(3(A+B)−4) queda como peor en |z|^−1 con logaritmos integrables,
pues A+B ≥ 1. Esto permite cuadratura radial directa. No demuestra el
intercambio de derivada e integral hasta altura infinita.

## R2422 · Contraste numérico del signo

Se integran nueve imágenes con triángulos radiales y una franja en la
celda de inserción. En el dominio modular se usa Gauss bajo altura uno
y en la vertical superior, con tres puntos medios horizontales en la
mitad positiva superior. Doble precisión, normalización FAC de origin-19.
Las columnas de malla son orden radial, orden exterior inferior, altura
de corte y máximo A+B. La última columna prolonga el integrando antes
de la medida dy/y² como v(y) proporcional a 1/y² desde el último nodo.

| Malla | Hasta el corte | Con prolongación |
|---|---:|---:|
| 6,3,2.4,6 | −120.456 | −133.639 |
| 10,4,2.4,8 | −120.044 | −133.499 |
| 8,4,3.2,7 | −128.526 | −135.522 |

El signo apoya la inestabilidad cercana. No se reproduce un valor
preciso de −121 para el coeficiente completo. De hecho en la tercera
malla y²v pasa de −551 a −688 entre alturas 2.36 y 3.13 mientras yv
cambia de −233 a −220. Si se prolonga como 1/y, el último resultado
pasa a unos −139. La malla 10,4,3.2,8 falla el control interno de
blocks en el nodo alto y se descarta entera. Las diferencias entre
mallas no acotan el error. Falta derivar la cola tras diferenciar y
controlar las cancelaciones del núcleo en altura. No se ha recalculado
la masa del otro punto, la degeneración ni el destino de la inestabilidad.

### Reproducción desde la raíz con el entorno activo

Se congelan los módulos auxiliares y se omite una importación ajena al
cálculo en la copia temporal. Las pruebas unitarias no requieren esta copia.

```bash
D=agents/opus-5.5-high
mkdir -p local/trace
git archive 258a0b7f "$D/scripts" "$D/data/e6_charge_rule.json" agents/dot/scripts | tar -x -C local/trace
sed -i '/^from origin9_gamma import/d' local/trace/$D/scripts/origin13_eight.py
git show ede8990b:$D/scripts/origin19_road.py > local/trace/$D/scripts/astra_ref19.py
export PYTHONPATH=src:local/trace/$D/scripts:local/trace/agents/dot/scripts:local
OPENBLAS_NUM_THREADS=1 python agents/astra/scripts/twisted_curvature.py
```

## R2423 · El tramo de 3,2 a 5 y la condición para invertir el signo

**Numérico, doble precisión.** Se conserva el núcleo de R2421. Para
repetir el cálculo con el entorno de la sección anterior se ejecuta
`python -m agents.astra.scripts.curvature_tail`. Las alturas son partes
imaginarias del parámetro modular, no distancias del espacio físico.

En cada nodo se traslada la inserción a la celda centrada restando un
periodo vertical si supera media altura y reduciendo la coordenada real
módulo uno. En la suma completa es una permutación de las nueve imágenes
módulo tres. Además se usa un orden par en la franja. Es un cambio de
representante y cuadratura conjunto. No se ha aislado cuál corrige el
fallo. Se mantienen los controles internos del núcleo. La malla antes
rechazada (10,4,3.2,8) da ahora −128,50643 hasta 3,2, frente a −128,52588
con la antigua (8,4,3.2,7).

Llamemos v(y) al promedio horizontal a altura y, antes de la medida dy/y².
Con u = 1/y la medida cambia a −du. Integramos entre 1/5 y 1/3,2 con
cuatro nodos de Gauss, sin prolongar una ley desde el extremo.

| Orden radial, corte de capas, nodos horizontales positivos | Aporte nuevo |
|---|---:|
| 8, 7, 3 | −6,08398 |
| 6, 7, 6 | −6,09631 |

Hasta 5 obtenemos así aproximadamente −134,6. Si esta parte tiene error
absoluto menor que 0,59, basta que v(y) ≤ 670 para toda altura posterior
para conservar el signo, pues 670/5 = 134. También basta y v(y) ≤ 6700,
pues 6700/(2 × 5²) = 134. Estas condiciones son suficientes. No se han
demostrado ni las cotas ni ese presupuesto de error. Una inversión
requeriría un promedio ponderado posterior superior a 670 bajo la misma
hipótesis de error.

**Diagnóstico exploratorio de la cola.** Valores de y v(y) en 4, 5 y 6
con (10,8,3) son −209,38, −201,47 y −196,31. Con (6,7,6) son −209,87,
−202,42 y −199,14. Ajustar y v = a + b/y con los dos primeros predice
−196,20 y −197,45 en el tercero. Es una comparación a posteriori.
La cola a/50 + b/375 sería −3,82 o −3,85 y el total rondaría −138.
La forma funcional se desconoce. A altura 7 la malla gruesa vuelve a
−209,25, por lo que no se extrapola una tendencia monótona. Para llegar
a una cota hacen falta el desarrollo del modo horizontal constante y
control de las cancelaciones en la reconstrucción del periodo.

## R2424 · Dos errores distintos en las alturas grandes

**Numérico.** En el entorno de R2421 ejecutar
`python -m agents.astra.scripts.cusp_images`. Se reutilizan los bloques
de ede8990b. Solo se sustituye temporalmente su inversa local en este
proceso. Se conserva el control absoluto y se añade uno relativo de 10⁻⁷.

1. Al recuperar el periodo T desde el cociente s de las dos funciones theta,
   la fórmula hipergeométrica necesita 1−s³. Si s es pequeño esa resta
   pierde precisión. Para τ = 0,25 + 6i, orden 10 e imagen horizontal +1,
   el residuo máximo absoluto anterior era 3,44 × 10⁻⁶, aceptable según
   el control original, pero el máximo relativo era 0,881. Es un error
   del cociente reconstruido, no un porcentaje de error de la masa.
   Para 0 < |s| < 0,02 se invierte ahora directamente en
   u = exp(2πiT/3). Las capas del hexágono dan
   s ≈ u(3+3u³+6u⁶+6u¹²)/(1+6u³+6u⁹+6u¹²).
   Se despeja el primer factor u y se itera cuatro veces desde s/3.
   El residuo relativo máximo baja a 5,38 × 10⁻¹⁵. Tres controles con
   suma directa de los dos hexágonos a 65 cifras contrastan la inversión.
   La integral sigue evaluada en doble precisión.
2. En cada uno de los dos grupos de imágenes desplazadas verticalmente,
   tres sumandos grandes se cancelan. A altura 7, orden radial 8 y tres
   nodos horizontales positivos, pasar de corte 8 a 12 en estos dos grupos
   mueve y v(y) de −192,39257 a −192,81295. El grupo central aporta
   −107,59022 y los otros dos −42,61137 cada uno. Con seis nodos,
   corte central 8 y corte externo 14 se obtiene −192,81294.
   El repunte a −209,25 de la malla gruesa de R2423 no es robusto.

| Altura y | y v(y), orden 6 | y v(y), orden 8 |
|---|---:|---:|
| 5 | −202,05244 | −201,66660 |
| 6 | −196,86304 | −196,50204 |
| 7 | −193,15621 | −192,81295 |

Aquí se usan tres nodos positivos, corte central 7 y externo 12.
Con los dos primeros valores de orden 8 se ajusta y v(y) = a + b/y,
con a = −170,67923 y b = −154,93688. A altura 7 predice −192,81307.
**Control posterior reservado** antes de ejecutar el punto 7,25 se fijó
−192,04983 con tolerancia 0,01. El resultado fue −192,04968 con cortes
8 y 14, misma malla horizontal y radial. La diferencia de 0,00016 se
refiere a una misma discretización. El cambio de orden radial en la
tabla es mucho mayor. No equivale a medir la masa con cinco decimales.

La contribución estimada por encima de 5 es a/50 + b/375 ≈ −3,83.
Se conserva la estimación global de R2423, alrededor de −138. No se
ha recalculado la parte baja con los nuevos cortes. La malla de orden
8 a altura 8 aún falla el control absoluto del núcleo, y no se usa.
Falta justificar analíticamente el decaimiento de los términos que
quedan tras sumar las imágenes. Ninguna de estas comprobaciones excluye
todos los vacíos en ocho dimensiones.
