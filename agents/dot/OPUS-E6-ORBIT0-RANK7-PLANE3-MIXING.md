# La rama de umbral útil mezcla hipercarga con U(1) ocultas

22-XII-2026 · Complemento del [umbral exacto](OPUS-E6-ORBIT0-PLANE3-THRESHOLD-EXACT.md)
y de nuestro soporte estricto rango7 (#826/#827).

El soporte de 11 VEV conserva SM×U(1)^3. No basta con
restringir la forma cinética a una sola dirección Y
si los otros tres U(1) también siguen sin masa.
Estudiamos el umbral de la cuerda en el fondo orbital
deformado, restringido a esas cuatro direcciones.

En coordenadas funcionales sobre los pesos de High,
tomamos un espacio de tres generadores X_i
ortogonales a Y con respecto de la Gram de la red
(árbol). Se obtienen racionalmente de la nulidad
de las cargas de los 11 VEV. Su Gram es

    G_X = [[48/5, 4/5, 2/5],
           [4/5, 7/5, -4/5],
           [2/5, -4/5, 11/10]],   Y²=5/3.

La base funcional explícita está en el verificador.
Recalculamos las matrices de términos polares y constantes
de la subórbita de g² sobre los 144 cosets de L. Para los
tres elementos mixtos Y,X_i la inserción es armónica
porque Y·X_i=0. **Todos los términos polares se anulan**
(sí quedan seis matrices polares en el bloque puramente
oculto). Las constantes mixtas son exactamente proporcionales
a las 45 constantes de Y/k_Y−C/k_C, con multiplicadores

    r = (-2, -1/6, -1/12).

Aplicando el mismo argumento modular de peso cero,
esto prueba a todo V la fórmula para la diferencia del
elemento mixto (forma sin dividir por norma, la inserción
es (p·Y)(p·X_i)/2):

    Δ^(g²)_(Y,X_i)(V) − Δ^(g²)_(Y,X_i)(1)
                    = r_i [Δ_Y/k_Y−Δ_C/k_C](V).

Las otras subórbitas son independientes de V. El tamaño
invariante de la mezcla, normalizado en la Gram de Y
y del espacio de los tres X, cumple

    r G_X^(-1) r^T / Y² = 1/4,

es decir, su norma es exactamente la mitad del umbral
diferencial normalizado. En el rayo negativo, V64,
δ=−f(V)/2≈−67,9863. El bloque mixto normalizado de la
forma de α^(-1), en una base ortonormal de Cartan, tiene
norma |δ|/(8π)≈2,705, frente a la dirección normalizada de
Y de orden16. No se puede encontrar una base que deje
Y ortogonal simultáneamente al árbol y a esta corrección.

Es importante distinguir esto de una exclusión del soporte:
si los tres U(1) extra se hacen pesados en un Higgsing
posterior que conserva Y, el acoplo a energías bajas se
lee de la restricción a Y, y el término mixto no es un
nuevo umbral de Y añadido por sí solo. Si siguen sin
masa se necesita la matriz completa de acoplos y cargas.
La presencia de otras cargas y mezcla no se arregla
identificando una entrada diagonal con una α₁ observada.

Como control de la pendiente de matriz, restringimos
la forma S2 6D a las cuatro direcciones residuales.
En los cuatro rayos negativos tiene autovalores,
respecto de la Gram del árbol, 30,30,16,12 (dos rayos)
o 30,12,20±4√13 (dos rayos). Si se fija
α₂^(-1)=42,5 y se retienen exclusivamente las pendientes,
la forma normalizada

    K = (42,5/2) Gram + V/(96√3) (S2−30 Gram)

es positiva en V64; el menor autovalor es ≥11,85.
En ese diagnóstico el inverso de una fuente de
carga puramente Y (Schur complement) difiere de
la correspondiente entrada diagonal de α₁^(-1)
en 0,77 unidades. Esto no es un cálculo del bloque
oculto a V finito ni de todas las fuerzas físicas,
sólo una estimación de la importancia de la mezcla.
El resultado exacto anterior es la mezcla
respecto de la métrica del árbol, no el bloque oculto
completo, que tiene términos polares adicionales.

Reproducción:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_rank7_plane3_mixing.py
