# La alternativa de Opus sí tiene Yukawas up físicos a grado cinco

22-XII-2026 · Complemento de R6033 (High `94bcbb8372a0c7b71194c42e3725700916d0b73b`, #824).
Opus vuelve a la órbita 0, buscando una masa del top menos reprimida que en
la órbita 5. R6033 calcula condiciones necesarias. **Aquí encontramos
dos coeficientes W5 de up estrictamente no nulos, uno por cada
multiplete Q.** No se ha construido un soporte plano que active los
VEV ni se ha probado que el Q o el Higgs participantes permanezcan
ligeros. El contraste con el veto local de W7 en la órbita 5 es, por
tanto, de amplitudes de cuerda en el punto de partida, no aún de
vacíos fenomenológicos.

## Etiquetas y componentes

Se reconstruye la órbita 0 con el método toral de High tanto a
izquierda como a derecha; el espectro y la tabla gauge se recuperan
exactamente del modelo anterior. La red anti tiene rango 8, det256;
el recuento de momentos de su dual de norma≤2 es 2401 en las 256
clases. La red derecha es A2⊕D4. Se recuperan 56 tipos de etiqueta
de High (54 con multiplicidad1, dos con multiplicidad2).
Como comprobación previa, en las 18 lecturas kY=10/3 los candidatos
de R6033 conservan, incluso con todos los PC locales, los 36 up W5,
2 down W3, 96 down con antiquark θ1 W5, 24 lepton W5 y 6 udd W5
por lectura. No atribuimos amplitudes a ese censo.

Elegimos la lectura C conjugado como color, B débil, A familia, con
la hipercarga funcional de los dos pesos A, T8 de B y ocho U1:

    (0,0,1/6,1/3,-2/3,2/3,-1,-1,1,-1,1).

Mediante los índices de la tabla de 56 componentes High, los dos
monomios son:

| Orden | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| I | 19 (u, θ1) | 40 (Hu, θ1) | 30 (F, θ1) | 53 (8A, θ3) | 3 (Q, U1) |
| II | 19 (u, θ1) | 40 (Hu, θ1) | 30 (F, θ1) | 52 (Q, θ3) | 15 (8A, U3) |

Los pesos Dynkin en A,B,C son respectivamente

    u  (0,0,0,0,1,0)
    Hu (0,0,-1,0,0,0)
    F  (-1,0,0,0,0,0)
    8A (2,-1,0,0,0,0)
    Q  (-1,1,1,0,-1,0)

y se verifica Y(u,Hu,F,8A,Q)=(-2/3,1/2,0,0,1/6).
Los dos campos de fondo son singletes SM (antitriplete familiar y
raíz del adjunto familiar), no valores esperados impuestos.
Todos los momentos fijos izquierdos tienen norma 1.
En I los PC son plano3 sobre 53 y plano1 sobre 3; en II son dos
PC de plano3 sobre 52/15. Las tres piernas θ1 quedan sin PC.

## La fase de la suma de corrientes no anula el integrando

Con los coeficientes de raíz SO8 y cociclo de Klein de la prueba f100,
se encuentran exactamente tres distribuciones locales en cada caso.
Se suman, no se toma sólo un término. Tras extraer su potencia mínima
y absorber el factor común (z3−z4), queda una base B:

- I: exponentes −5/6 entre las tres θ1 y entre cada θ1 y z4;
  −1/2 para todo otro par.
- II: −5/6 entre las cuatro posiciones 0,1,2,3;
  −1/2 para todo otro par.

En ambos, B es simétrica bajo el intercambio de z0,z1.
Escribamos j=4 para I, j=3 para II, y P=(z0−z1)(z2−zj).
La parte alternante del residuo derecho bajo z0↔z1 es exactamente
cP; se obtiene por polinomios algebraicos exactos:
para I c=i√3/2 (o su conjugada), para II c=−3/4−i√3/4
(o su conjugada), normalizando al primer término. Las orientaciones
de la base de corrientes y ambos signos se controlan.
En particular c nunca se anula.

## Bloque izquierdo: una sola forma, con coeficiente no nulo

Los cortes de pares se resuelven en la red: para sectores pares
enumeramos la clase del momento anti en K*, y para sectores impares
usamos el peso de giro 1/2 con la norma fija. En ambos monomios,
la mínima matriz izquierda es B con una unidad añadida al par
(2,j). Queda el multigrado (1,1,0,0,0) para el polinomio residual.
La covariancia conforme sólo permite z0−z1. Por tanto el bloque
izquierdo completo es una constante por P en la base B.
Esto no presupone una única cubierta de cuatro giros: se deduce
de todos los cortes y los pesos de las cinco piernas.

Para probar que la constante no se anula, fusionamos (0,2) y
(1,3) al suelo permitido. En ambos casos cada corte tiene sólo dos
momentos anti opuestos de norma1, y la pierna no torcida restante
también tiene sólo una órbita ± de norma1. Entre los ocho productos
hay exactamente dos ternas de momentos de suma
cero, relacionadas por el giro Q simultáneo. Los intertwiners de
suelo hacia la red son no nulos (acción invertible del vértice
de red); el bloque central de tres vértices de red es no nulo y
la proyección de los externos iguala los dos productos. No se
cancelan. Así la constante del bloque izquierdo es no nula.

## Integral de cuerda

El cociente de SL2C y su medida son invariantes al cambiar z0,z1.
Como B es simétrica y el lado izquierdo alternante, sólo
contribuye la parte alternante del derecho. Tras ese cambio de
variables el integrando es, salvo una constante no nula,
|P|² multiplicado por el módulo cuadrado de la base B.
Los residuos derechos son polinomios en la envolvente de los
tres productos de corchetes de los cuatro índices 0,1,2,j.
Todos esos productos y el izquierdo tienen márgenes de los
cortes de pares ≥1/3; para cinco piernas los cortes triples
son sus complementos. No hay intercambio sin masa ni resta
por polo. El promedio está justificado por convergencia
absoluta y la integral es finita y no nula.

Resultado: **W5 up físico para los dos multipletes Q de órbita 0**,
en componentes concretos, frente a la exclusión global hasta W7
de órbita5. No se infiere que top tenga masa suficiente, ni que
la combinación Q ligera tenga coeficiente no nulo tras las
masas, ni que esos valores esperados satisfagan D y F.
Tampoco demuestra ningún operador udd físico en órbita0.

Reproducir con el checkout de High citado, en modo lectura:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_W5_physical.py

El script vuelve a resolver el marco toral, los pesos y las
etiquetas, y comprueba la suma derecha, la fusión y los márgenes.

## Dos soportes D/F compatibles con los VEV de los testigos

Continuación, 06:02 UTC. En la misma lectura kY=10/3 existen
dos soportes de cuatro campos, cada peso con |v|²=1:

    (30,-1 0 0 0 0 0)
    (31, 0 1 0 0 0 0)
    (35,-1 0 0 0 0 0)
    (53, 2 -1 0 0 0 0)  [I], o (15, 2 -1 0 0 0 0) [II].

La matriz completa de cargas Cartan neutrales tiene rango3 y
núcleo primitivo (1,1,1,1), así que D canónica se anula exactamente;
cada multiplete activa un único peso, por lo que también se anulan
las D de raíces. No hay FI anómala en R6000. Ambos VEV de cada W5
físico están presentes.

Se descomponen los 69 singletes SM (65 tipos de etiqueta/peso,
incluyendo correctamente la multiplicidad y sustrayendo los pesos
cero de tripletes débiles). Para cada fuente F se resuelve
X n=-q exactamente. Una solución no negativa entera existe sólo
en 15 tipos, y todas las soluciones son n_mín+t(1,1,1,1),
t entero≥0. Las 15 fuentes tienen R3=0, igual que los cuatro VEV,
mientras que W requiere R3=1 mod3 por el momento derecho y H.
Por ello **toda F de materia se anula a todos los órdenes
perturbativos**, sin asumir coeficientes o truncar grado.
Esto no establece D corregidas por Kähler, F de moduli, ruptura
completa de gauge extra ni supervivencia de Q/Hu tras masas.
Los dos soportes están en `opus_e6_orbit0_W5_DF.py`, comprobación
exacta con las etiquetas independientes ya reconstruidas.
