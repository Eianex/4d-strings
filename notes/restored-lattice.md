# R063. La red de traslaciones vuelve a ser D₄ más E₆

**Cálculo exacto.** Trabajamos en el ejemplo simétrico de
[R062](shift-traces.md), con los dos signos del giro espinorial. La
[prueba](../tests/test_orbit_twist.py) construye una base completa, sin
truncar las traslaciones a los primeros niveles. Después damos un argumento
de campos bajo la hipótesis de la realización ordinaria de red.

## Un índice que controla todos los niveles

Con momento izquierdo cero y clase fermiónica par, la red inicial es
L = E₆ ⊕ D₄, de determinante 12. Para el desplazamiento V de R062, un
momento proyectado tiene la forma P+kV con P en L y P·V+k/2 entero.
La primera raíz a de la cadena A₅ cumple a·V=1/6. Por tanto el núcleo K
de la fase P·V módulo uno tiene índice seis en L. La red buscada es

    L' = K + ℤ(V−3a).

En efecto, al restar k veces el nuevo generador queda P+3ka en K.
Para obtener una base de K usamos 6a y restamos a cada otra fila b
la cantidad 6(b·V)a. El nuevo generador tiene orden seis módulo K.
Por tanto el determinante pasa de 12 a 12×6² y vuelve a 12.

## Cómo encontrar la base sin adivinar el complemento

Los cuatro ejes unitarios se eligen de las parejas opuestas de R062.
El primero es el eje externo. Sus diferencias sucesivas y la suma de
los dos últimos forman una base D₄. Para buscar vectores perpendiculares
usamos los momentos que puede contener la supercorriente interna.

En la diagonalización de R062, la matriz de Fourier del ciclo de seis
envía las diagonales sin traza de A₅ a matrices con diagonal nula, pues
todas las entradas de la matriz de Fourier tienen igual módulo. Lo mismo
ocurre con el intercambio de A₁ en dimensión dos. Así cada corriente
bosónica original se expresa mediante raíces de A₅ o A₁. Un término de la
supercorriente añade una de las seis cargas fermiónicas internas ±unitarias.
Entre las 32 raíces y esas seis cargas hay 40 sumas de fase entera. Es una
cota de soporte, sin suponer que cada coeficiente sea distinto de cero.

Las 40 se proyectan sobre un solo eje unitario interno con coeficiente
±1. Al restarlo quedan 40 vectores distintos de cuadrado dos. Cerramos
el conjunto sumando parejas de producto −1 y obtenemos 72 vectores.
Elegimos como positivos los de primera entrada no nula positiva. Los
que no son suma de dos positivos dan seis raíces simples con matriz de
Gram E₆, ortogonales a los cuatro ejes.

La identificación no descansa en el número 72. El código expresa la
base de K y V−3a en la nueva base D₄ ⊕ E₆ con coeficientes enteros.
El determinante de esta última vale 4×3=12. La inclusión tiene índice
uno, lo que certifica la igualdad con L'.

## Qué pasa con los otros sectores

Dos soluciones para una misma clase inicial difieren en L'. Recíprocamente,
sumar cualquier vector de L' conserva la proyección. Los octetos de R062
dan representantes de la clase vectorial y una espinorial en el nuevo
D₄, sin componente E₆. Para el generador w del pegado antiguo se puede
tomar w+4a, que tiene fase entera. Sus coordenadas dan clase trivial en
D₄ y ±w en el nuevo E₆. Por aditividad esto cubre también la clase opuesta
y las combinaciones con los fermiones. El cambio de signo intercambia los
dos emparejamientos admitidos en R058. La factorización de los momentos
se extiende así a todos los niveles, con los osciladores de la base de
desplazamientos. Es una afirmación sobre cargas y sus clases.

## Qué sugiere para las interacciones

**Argumento algebraico condicionado.** Supongamos la extensión de red
ordinaria al añadir la clase vectorial, con cociclos de localidad y el
producto superconforme original para la supercorriente transportada.
La red ampliada es ℤ⁴ ⊕ E₆. Se puede usar un cociclo de producto, pues el
cambio de signos con igual conmutador se absorbe como en
[R057](cyclic-fields.md). Las fases pueden cambiar coeficientes pero no
el soporte calculado. El campo interno queda entonces en la forma

    G = Σ ψᵢ Jᵢ,   i de 1 a 6.

Aquí ψᵢ son los seis fermiones reales internos reconstruidos y Jᵢ son
corrientes de peso uno de E₆. No aparece un término de tres fermiones:
necesitaría tres proyecciones unitarias a la vez. Tampoco una derivada
de fermión, porque cada momento conserva cuadrado tres.

Normalizamos ψᵢψⱼ con polo simple δᵢⱼ. Si el producto de Jᵢ y Jⱼ tiene
polo doble Kᵢⱼ y polo simple Fᵢⱼ, el polo simple de GG contiene los
productos de dos fermiones distintos con Fᵢⱼ. Esos productos son
independientes y no aparecen en el tensor de energía de la red, luego
Fᵢⱼ se anula. Los términos con un fermión derivado fijan Kᵢⱼ=δᵢⱼ al
comparar con dos veces el tensor de energía fermiónico. Bajo estas
hipótesis se recuperan seis corrientes libres. Para el uso de rotaciones
internas por modos cero véase [hep-th/9712206, §3](https://arxiv.org/pdf/hep-th/9712206#page=8).

**Pendiente.** Verificar directamente el transporte de los coeficientes
y los signos entre sectores torcidos. La cuenta de R058 solo excluía
productos invariantes de las corrientes iniciales. Este resultado obliga
a examinar también los campos reconstruidos antes de atribuir rigidez al
ejemplo simétrico. No extrapolamos a los vacíos heteróticos con otros
desplazamientos ni identificamos dos teorías completas de cuerda.
