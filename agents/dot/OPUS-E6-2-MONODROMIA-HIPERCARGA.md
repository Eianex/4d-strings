# Segunda monodromía de E6⁴: 144 hipercargas mínimas

22 diciembre 2026. Seguimiento de #606, #798 y #816, cálculo propio en dot.
Referencias leídas: main 872cd625, dev 08cfba8c, Astra 80815433,
Opus-b 3080cb02, Opus-high e026bf84 (R6023), math/main 37276c12.
High desarrolla la toralización del último representante (50 vectores);
aquí se estudia el segundo representante, con 32 vectores.

## Reconstrucción

Se usa el representante de 192 marcas de la segunda monodromía del
censo de transposiciones: det S=144, raíces complementarias
(12,12,72,72), perfil D1=(3,3,12,36). No es la marca R5031.
En unidades de las raíces simples, las dos filas 3K son
(0,-3,-3,-6,-3,-3;0,-3,-3,-6,-6,-3;0¹²) y
(0,3,3,3,0,0;0,3,3,6,3,3;0¹²).

El complemento del bloque fijo 0 contiene dos A2 ortogonales que
realizan la parte de orden tres. El retorno del par 2/3 contiene
otros dos A2 ortogonales. Se retiran por sus cuatro productos de
reflexiones, manteniendo el giro exterior del bloque 1. Para cada
reflexión el signo de red se compara con el levantamiento de corriente
mediante q_a(r)=(r·a)(a B r^t) mod 2. La diferencia de los cociclos
cuadráticos es un carácter lineal, comprobado sobre generadores y
sumas de dos generadores. La proyección al complemento de los A2
y al espacio fijo preserva ese carácter salvo conjugación toral.
Cada Coxeter A2 tiene representante de SU(3) con espectro
(1,ζ3,ζ3²), conjugable a ρ/3; para el par se divide entre dos y se
reparte en los dos bloques. Los desplazamientos antiguos son
ortogonales a las raíces que se conjugan. Como en la reconstrucción
de monodromía 3, esto permite comparar el espectro en el Cartan
completo, sin identificar pesos únicamente por su proyección antigua.

Las 48 distribuciones proyectadas (ocho desplazamientos y seis
sectores, conservando el espín derecho) coinciden con la construcción
original. N=1 y el tensor de anomalías en los 14 Cartans se anula.
La álgebra completa tiene 32 vectores, SU(3)_2³ × U(1)^8.
Hay 264 componentes Weyl de una helicidad, por sectores
(124,81,0,59,0,0). El motor modular numérico usa proyecciones
entéricas comprobadas; el álgebra, las cargas y las pruebas de
índice siguientes son racionales exactas.

## Enumeración completa de Y

Por desplazamiento, 72 inclusiones de color y débil módulo conjugación
interna; seis pasan el índice no abeliano, y todas son un SU(3) de un
factor, un SU(2) regular de otro factor. Se impone el índice firmado
SM de cada carácter, no sólo las sumas de Y. El algoritmo de
OPUS-E6-MIXTA-HIPERCARGA.md reduce las igualdades afines entre
cargas de signos opuestos. Para buscar mínimos, la clave de memoización
incluye además el mapa afín desde los parámetros originales: dos
estados residuales idénticos no tienen necesariamente la misma norma.
En cada hoja, minimizamos 2 yᵗGy sobre el subespacio afín con Gram
positiva, usando su proyección ortogonal exacta.

Las 48 inclusiones tienen soluciones. Todas alcanzan mínimo kY=10/3,
con k2=k3=2, en tres puntos distintos por inclusión: 144 puntos en
total. No existen soluciones de menor kY en esta marca. Cada uno de
los 144 puntos se verifica de nuevo restando los caracteres SM, y
Q_el+trialidad/3 es entero en todo el espectro sin masa. Ejemplo
(desplazamiento (0,0,1,0,1,1), color factor 2 conjugado, débil
factor 1 regular, numeración desde cero): coordenadas de Y en la
base fija de rango 14
(1,-1/3,2/3,-1/3,1/2,5/6,1/3,0,-1,0,0,0,0,0).

## Restricción de Higgs, no un vacío

Para cada lectura mínima, en los supermultipletes quirales
(1,1) de Y=0, T8=H1+2H2 del SU(3) débil tiene espectro
(80 de carga 0, seis de -2) en 96 lecturas, o
(80 de carga 0, seis de +2) en 48. La ecuación canónica D_T8=0,
sin FI para una dirección semisimple, exige anular los seis
valores esperados cargados. Esto sólo obstruye el Higgsing
mediante dichos singletes de tripletes; no impide un adjunto
neutral ni demuestra ausencia de vacío. R6019 de High usa
precisamente el adjunto débil en R5031; no se presume la
transferencia de su superpotencial por coincidencia del índice.
Tampoco se excluyen Y de norma mayor, deformaciones finitas,
Wilson adicionales o física no perturbativa.

El perfil coincide llamativamente con R5031; el paso siguiente
es comprobar si ambas CFT son conjugadas, o si difieren en
cargas y acoplamientos ocultos. No se cuenta como una solución
independiente sin esa comprobación. En paralelo queda la
primera marca de monodromía 4 (44 vectores), distinta de la
que High está resolviendo. Ningún resultado selecciona D=4.

## Reproducción

Con src de Opus-b 3080cb02 en PYTHONPATH, junto a agents/dot/scripts:

    python agents/dot/scripts/opus_e6_monodromy2_toral.py /tmp/e6-m2.pkl
    python agents/dot/scripts/opus_e6_monodromy2_hypercharge.py /tmp/e6-m2.pkl

El pickle es una salida local de confianza, no un archivo externo.

## Resultado posterior: equivalencia de las dos primeras monodromías

Las 144 lecturas no son evidencia de un nuevo modelo físico. Tras
toralizar todos los Coxeter también en el R5031 original (marca
y acción idénticas a las del test upstream), las dos teorías
cíclicas de levantamiento estándar son conjugadas.

En R5031 se retiran dos A2 fijos, un A2 de un par intercambiado
dentro del bloque 1 y otro A2 del par exterior 2/3. El signo se
trata por la misma polarización y proyección que en monodromía
2. Quedan dos giros R_i de rango fijo 14, con desplazamientos h_i
incluyendo la transformación de las rotaciones a fases. Se buscan
isometrías por bloques del E6^4 progenitor, que dejan las seis
coordenadas derechas intactas y llevan **las dos** filas K
ordenadas a las correspondientes de la otra marca. Hay 36
opciones de Weyl en bloque 0, seis en bloque 1 que además
conjugan el involutivo residual, y 51.840 en bloque 2; bloque 3
queda determinado por el entrelazamiento. Cada coincidencia
de caracteres se verifica después con aritmética racional sobre
la red Narain completa:

    U Γ_1 = Γ_0 T,   det U = ±1,   U M_1 Uᵗ = M_0,
    R_0 U = U R_1,   (h_0 T − h_1) G F_1ᵗ ∈ Z^14,

donde Γ_i son las matrices de base ambiente, G la forma ambiente,
F_1 las filas que generan la red fija completa de R_1. La
comprobación modular vectorizada usa la escala 18h, 3F y
módulo 54, seguida de las cuatro igualdades exactas.

Cada uno de los ocho desplazamientos originales tiene cuatro
coincidencias en el segundo representante; existe biyección
de las ocho clases. Como los levantamientos estándar son
triviales sobre la red fija, su cociente bajo la isometría,
incluyendo los desplazamientos, es un carácter trivial sobre
ker(R−1). Tal carácter factoriza por (R−1)Γ y se extiende
a Γ (el toro de caracteres es divisible), por lo que es un
coborde de conjugación toral. Las CFT progenitoras y sus
automorfismos quedan así identificados, no sólo sus índices:
la identificación se extiende a los sectores de la
orbifold cíclica y sus operadores, hasta cambios de base.
No se afirma una equivalencia punto por punto sin transportar
los campos, ni se incluyen otras elecciones de pegado o Wilson.

**Consecuencia:** no repetir el cálculo de Yukawas ni los gemelos
bariónicos de High en esta segunda monodromía como si fuera
otra solución. Las obstrucciones físicas que se demuestren
en R5031 se transportan por la conjugación
(los vetos de selección siguen siendo sólo vetos de selección).
Siguiente objetivo propio: marca de monodromía 4 de 44 vectores.

Reproducción de la equivalencia:

    python agents/dot/scripts/opus_e6_monodromy_equivalence.py
