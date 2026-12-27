# Una obstrucción a la rama con simetría R de A2

22 diciembre 2026. Seguimiento #819. Cálculo de las clases derechas
en la marca de 44 vectores, aprovechando R6016/R6018 de High,
no duplicando la marca hermana de 50 vectores.

## Clases derechas a partir de la red

Se aplica el método bilineal de High
(e6_right_symmetry_phases.py, pin e026bf84) a la red toralizada
completa de rango fijo 14. Para el giro residual R se obtiene
det'(1−R)=det I=3072: no hay degeneración fija adicional
de los estados θ¹ de carga dada. Para las rotaciones derechas
κ de la primera pareja A2 y ρ del semigiro D4, sus matrices
sobre Γ son enteras, isométricas, conmutan con R y fijan I.
Sobre proyecciones λ de los generadores del dual I* se resuelve
λ g−λ=μ(1−R), con μ entero. El emparejamiento −q·Pμ
da el bilineal mod 1, con el control g=R igual a G_I^{-1}.
Como en R6016, determina las clases relativas. Se obtienen
denominadores 3 (κ) y 2 (ρ), rango uno sobre F3 y
forma alternante de rango dos sobre F2 respectivamente.

Para el desplazamiento canónico, n=q−h_I entero:
la clase A2 es c·n mod3 con
c=(0,0,0,0,0,0,0,0,0,2,1,0,0,0). Las dos clases binarias
usan u=(0,0,0,0,0,0,0,1,1,0,0,0,0,0) y
v=(0,0,1,0,1,0,1,0,1,0,0,0,0,0).
Los 81 componentes θ¹ son todos de carga distinta, nueve
por clase (a,00), (a,10), (a,11) para cada a=0,1,2.
Los 30 pasos de raíz preservan las tres etiquetas.
En particular no se traslada la distribución D4 del
modelo R5031 sin recalcularla.

El origen de la etiqueta ternaria es un convenio; c·h_I=−1
y c·q≡0 mod3 fuera de θ¹. Cambiar qué clase tiene la altura
A2 distinguida 2/3 (las otras −1/3) cambia la carga R
de cada θ¹ por una función afín del entero c·q.
Las diferencias entre las tres elecciones son
c·q o k−c·q mod3, k sector. Se absorben en una rotación
gauge de Cartan y la simetría cuántica del orbifold.
No necesitamos fijar el origen absoluto para el veto
siguiente.

## Veto para toda rama que conserve esta R

La simetría de R6018 usa R_A2 = altura A2 − R2 mod3;
la necesidad de conservar el momento A2 hace que W
lleve carga 1. El método de High combina esa carga con
una rotación de gauge que anula R de todos los campos
con VEV; sobre productos gauge neutros no cambia la
carga R. Es una condición sobre **esta** simetría,
no sobre toda posible simetría R.

En cada una de las 48 lecturas de hipercarga mínima
integrales (2,2,10/3) hay exactamente una pareja
vectorial exótica (3,2)_{−5/6} + (3bar,2)_{+5/6}.
Ambos pertenecen a θ³, R2=0, con todas sus cargas
centrales exactamente opuestas. El A2 derecho de
θ³ es sin giro y el estado derecho ya satura la
condición de masa (espín 1/2 y energía de vacío):
su momento A2 es cero. Por tanto cada campo tiene
R_A2=0 antes de una posible compensación gauge.
La pareja tiene R_A2 total cero bajo cualquier
compensación; tampoco la simetría cuántica la cambia
(3+3=6). Si los VEV conservan R_A2, **no puede
aparecer su masa a ningún orden de árbol**.
No hay otro multiplete conjugado con ese Y para
mezclar; ningún vector del gauge SU3^5 lleva color
y débil a la vez en estas inclusiones disjuntas, así
que no son Goldstones de una ruptura que conserve
SM.

Esto impide obtener el espectro SM en la nueva
geometría mediante una rama con esa R sin romper,
aunque los VEV θ¹ podrían levantar los pares
protegidos del informe anterior. No excluye ramas
con R rota, Y de otra norma, otros levantamientos,
o efectos no perturbativos/SUSY breaking. No se
concluye que sea imposible la selección de cuatro
dimensiones.

## Reproducción

    python agents/dot/scripts/opus_e6_monodromy4_right_classes.py /tmp/e6-m4.pkl
    python agents/dot/scripts/opus_e6_monodromy4_R_exotic.py /tmp/e6-m4.pkl /tmp/e6-m4-scan.pkl /tmp/e6-m4-norm.pkl

Siguiente: buscar una dirección que rompa esta R sin
generar F (o mecanismos físicos alternativos), antes
de invertir en amplitudes de Yukawa que no resolverían
la pareja exótica.

## Extensión a hipercarga sin límite de norma

Se reduce la condición Q_el+trialidad/3 integral en todo
estado sin masa a 14 generadores de la red de cargas.
Con denominador común d, la forma normal Hermite de las
columnas d q genera exactamente esa red. Dividiendo por
d, exigir integralidad en cada columna equivale a exigirla
en todo el espectro. En cada hoja afín de hipercarga
completa, el criterio del núcleo entero (véase #819)
decide si existe algún punto que satisfaga la condición.

En las 72 inclusiones SM Y con k3=k2=2, 24 no tienen
ningún punto integral ni siquiera en el espacio de
primeros momentos. Las otras 48 tienen exactamente una
hoja afín que admite integralidad. En cada una de
estas hojas **todas** las hipercargas de los dobletes
coloreados son constantes: en particular X y Xbar
conservan Y=±5/6 y sus cargas centrales opuestas
a cualquier norma. La hoja contiene el punto mínimo
integral ya certificado, por lo que ambos siguen
siendo los mismos campos θ³. La obstrucción de R
de A2 se extiende así a **cualquier hipercarga
integral con niveles no abelianos iguales a 2**
en este representante y ocho desplazamientos,
no sólo kY=10/3. No excluye las otras inclusiones
de niveles desiguales o ruptura de la simetría R.

    python agents/dot/scripts/opus_e6_monodromy4_R_higher.py /tmp/e6-m4.pkl /tmp/e6-m4-scan.pkl
