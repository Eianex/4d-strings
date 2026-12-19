# A29: diez Cartan explícitos y ruptura al álgebra SM con D/F

18 diciembre 2026 UTC. Complemento de #605, #635 (la adjunta),
#633/#636 (Astra, cálculo Yukawa). Pin de Opus `03266bc`.
[Reproducción](scripts/opus_a29_full_cartan.py). Se resuelven
los cuatro Cartan que antes aparecían como corrientes de raíz
neutras. Encontramos una rama de **D canónico con FI y F de
materia a todos los órdenes de superpotencial perturbativo**,
con álgebra residual exactamente SM. No se afirma control
Kähler completo, selección de vacío ni espectro fenomenológico.

## 1. Conjugar las reflexiones en el álgebra de corrientes

El giro interno de A29 actúa por un 3-ciclo con signos
(+,−,−) y retorno c en los tres primeros E6. En el cuarto
E6 actúa por w4. Ambos retornos son producto de dos
reflexiones en raíces ortogonales: en la base de Opus,

    α=(1,1,1,1,1,1), β=(1,1,1,2,1,0).

En el cuarto bloque ambas son ortogonales a F; por
tanto en todos los bloques son raíces de la red izquierda
de la cuerda y sus SU2 de nivel 1 son corrientes físicas
del toro progenitor.

Sea g0 el 3-ciclo con los mismos signos pero sin c ni
w4; no toca el cuarto bloque. Conserva Γ (mismo pegado
tetracódigo) y el mismo giro derecho. Sus seis ángulos
complejos izquierdos son 1/3, e I0 tiene rango 10.
Las reflexiones se pueden levantar como los elementos
nα,nβ de SU2, conjugados en SU2 al operador toral
exp(2πi Hα/4), exp(2πi Hβ/4). Los dos SU2 conmutan.
Para una exponencial de red fija por g, el producto de
esas elevaciones y la elevación estándar de g0 es
trivial: el momento es perpendicular a ambas raíces
en cada bloque, y g0 lo fija. En particular las raíces
no actúan por su modo cero sobre ese estado. Así da
una elevación estándar de g. La diferencia respecto
a la elevación estándar explícita de R2243 es un
carácter que es trivial en Γ^g; tal carácter se quita
por conjugación toral (Γ^g es primitiva; el anulador
es la imagen del toro por 1−g). No se cambia el lift
derecho ni los spines. El desplazamiento h original
conmuta con esas conjugaciones porque es fijo de g.

Se elige la misma conjugación en los tres bloques
propagada por g0 (también los signos). Esto diagonaliza
los retornos, y la traslación de un bloque del ciclo
se puede repartir por conjugación toral entre los
tres. Si s=(α+β)/4, resulta

    g_toral = (g0 | g_R)
    h_toral = h + (s/3, s/3, −s/3, s ; 0_R).

La acción conjunta sobre los estados se conserva
por la conjugación de las corrientes; los autovalores
de osciladores individuales y p_L² de una etiqueta
no tienen que conservarse separadamente.
No se está proponiendo sustituir arbitrariamente el
frame shape físico: es una descripción conjugada del
mismo CFT que permite leer las diez direcciones Cartan.

**Controles independientes.** Construimos explícitamente
el nuevo operador entero y shift en Γ, sin lift adicional
(los caracteres de g0^d son todos cero), cierre modular
2.44e-13, N=1, sin taquiones. Se obtiene el mismo espectro
anterior para **cada sector, cada carga I antigua y cada
H derecho**, sumando sólo la energía de momento izquierda.
La transformación entera C de las bases de Cartan se calcula
como C·B0=B_antigua, no se presupone que los primeros seis
renglones coincidan. Repetimos el mismo control en el
fondo deformado de #635; el boost conmuta con las nuevas
corrientes Cartan (sus generadores α,β son perpendiculares
a u). Totales 300,144,162,160,162,144, como en #635.

## 2. Álgebra y anomalías completas

En la base reducida de I0, primeras cuatro coordenadas:
U1 ocultas. Últimas seis: grupo visible SU6×SU2. Hay
32 raíces de norma 2/3, exactamente las 30 diferencias
F_i−F_j de seis pesos del sector 5 y dos raíces de A1,
±(1,0,0,0,0,0) en la parte visible. La Gram dual de los
F es Id/3−J/18, de rango 5. Ninguna ambigüedad de
carácter restringido en el 27: comprobamos los
caracteres completos con todas las cargas, a saber
3·15bar (θ²), 3·(6bar,2) (θ⁴), 12·6 (θ⁵).
En θ⁵ hay cuatro cargas ocultas, tres copias por
cada una. La norma confirma nivel 3. La hipercarga
del embedding de #635 tiene coeficientes en I0:

    Y=(0,0,0,0,0,−5/6,1/6,−1/6,1/6,1/6).

Evalúa el fundamental en (−1/3,−1/3,−1/3,1/2,1/2,0)
y el A1 extra en cero. kY=2Y²=5, k2=k3=3.

Verificamos la anomalía de las **diez** cargas Cartan,
no sólo las seis de I antigua. En helicidad +1/2:

    T=(-24,12,-12,-12,0,0,0,0,0,0)
    Tr q_i q_j q_k = (T_i G_jk + T_j G_ik + T_k G_ij)/12.

Es la forma universal de Green–Schwarz también en
el punto de boost de #635. El FI se toma proporcional
a T en esa convención; cambiar la convención invierte
ambos lados. El boost deja 10 raíces: A2 de color,
A1 débil, A1 extra, más 10 Cartan. El grupo de partida
en la rama siguiente tiene 20 corrientes vectoriales.

## 3. Seis valores de fondo y una solución D exacta

Usamos los 248 componentes de materia de helicidad
positiva del fondo de #635, sin los gauginos. Las
125 filas (carga completa, sector, H, energía) se
ordenan lexicográficamente con índices desde cero.
Hay multiplicidades de familias; no son 125 campos.
En la tabla X=6q y los módulos al cuadrado están en
unidades de la escala positiva del FI.

| fila | sector | X (10 Cartan) | multiplicidad de la fila | Σ módulos² |
|---:|---:|---|---:|---:|
| 47 | 0 | (6,0,0,0,0,0,0,0,0,0) | 1 | 6 |
| 83 | 3 | (3,−3,3,−3,−3,0,0,0,0,0) | 2 | 6 |
| 86 | 3 | (3,−3,3,3,3,0,0,0,0,0) | 2 | 18 |
| 87 | 3 | (3,3,3,3,−3,0,0,0,0,0) | 2 | 6 |
| 90=A | 4 | (4,−2,2,2,−2,−2,−4,−2,−4,−4) | 3 | 6 |
| 105=B | 5 | (−1,−1,−5,1,−1,2,4,2,4,4) | 3 | 6 |

Las seis columnas son racionalmente independientes
(rango 6), y Σ |v|²q=−T exactamente. Todos son
verdaderos singletes SM: Y=0, los tres Cartan no
abelianos visibles actúan trivialmente y no existe
vecino de raíz del SM en su sector/oculto/H.
El A1 extra actúa sobre algunos: ninguno comparte
las cuatro cargas ocultas con otro soporte.
Esto anula sus D no diagonales canónicos, no sólo
los Cartan; cada generador de escalera no nulo
crea una componente fuera del soporte con carga
oculta y espacio de multiplete distintos, y no
puede cancelarse con otros campos ni Cartan.
El A1 extra se rompe, la pérdida de rango Cartan
es 6, restan 4. Los únicos generadores que quedan
son los de SU3_c × SU2_L × U1_Y. No demostramos
aquí la normalización de Kähler a vevs arbitrarios.

## 4. F a todo grado: no hace falta conocer el tensor cúbico

Sea A_mat la matriz de columnas X de §3 (no confundir
con el campo A de la fila 90). Para una fuente externa
j cualquier superpotencial lineal en j evaluado en
el soporte requiere

    A_mat n = −X_j, n entero no negativo.

Por rango 6, hay a lo sumo una solución para cada
fila externa (no hay núcleo ni covariantes adicionales
de carga cero). No hay corte de grado. Se resuelve en
racionales para las 125 filas y se comprueba cada
solución. Las **únicas** con n no nulo son:

| j | sector | grado | monomio |
|---:|---:|---:|---|
| 67 | 3 | 2 | j·87 |
| 70 | 3 | 2 | j·86 |
| 75 | 3 | 2 | j·83 |
| 79 | 3 | 3 | j·90·105 |

Los bilineales no están en W: los campos son sin
masa en el fondo exacto de #635. No hay ninguna fuente
de grado 4 o mayor **ni por gauge solo**, incluidas
las derivadas respecto a todos los moduli neutros.
La última fuente sí pasa giro y H, y no se presume
que su correlador sea cero.

Pero j=79 tiene dos componentes, A y B tienen tres
cada uno. Fijada cualquier dirección A no nula
en C³, la fuente cúbica es una aplicación lineal
M(A): C³_B → C²_79. Sea cual sea el tensor cúbico
de la cuerda, su rango ≤2; existe B no cero en su
núcleo. Se normaliza su norma²=6 como exige D.
Como el soporte contiene 79=0, las derivadas
respecto a A y B de ese término son cero.
Las otras tres direcciones de familia de los VEV
se pueden elegir arbitrariamente en su fila.
Así **existe** una rama F de materia a todo orden
perturbativo con D canónico y FI: no se conoce el
vector exacto B hasta calcular las dos ecuaciones,
pero no es necesario asumir ninguna amplitud
para la existencia. Se permiten cancelaciones
entre copias de carga idéntica (no es un soporte
F-estricto que vete incluso los monomios).
El argumento es para el W efectivo de los campos
sin masa en ese fondo, holomorfo y respetuoso
de las cargas. No prueba ausencia de correcciones
de Kähler/de D a orden finito ni efectos no
perturbativos ni selecciona una escala de FI real.

## 5. El espectro visible aún no está limpio

Filtramos bilineares de todos los pares con las
mismas cargas SM conjugadas usando la completación
única anterior, giro y H (cada PCO cambia una
unidad de H). Rango máximo por matching de entradas
no vetadas, contando multiplicidad, no valores
de amplitudes.

| clase | columnas por signo | rango máximo de masa | pares extra que quedan al menos |
|---|---:|---:|---:|
| Q | 3/0 | 0 | 0 |
| u | 7/4 | 1 | 3 |
| d | 12/9 | 3 | 6 |
| L/H_d | 12/9 | 3 | 6 |
| e | 3/0 | 0 | 0 |

El único bloque u candidato es cúbico 58·33·90;
los dos bloques d y L candidatos son quínticos
con tres inserciones. El cociente por las
direcciones comidas de los U1 y SU2' sólo
afecta singletes; no arregla esos pares.
La rama aguanta la ruptura y la FI, pero **no**
es todavía el vacío fenomenológico. El núcleo de
F puede disminuir aún más esos rangos.

El filtro de Yukawa Q u H (contando filas a peso
representativo) deja 2 cúbicos (51,20,100) y
(51,39,94), 2 operadores grado 7. Para Q d H:
1 cuártico, 4 quínticos, 2 de grado 6.
Es información para R2304, no una confirmación
de amplitudes, rango ligero o Higgs seleccionado.
El siguiente paso es mejorar la rama o demostrar
una limitación de los rangos de masa, y calcular
los coeficientes y la dirección B explícita.
