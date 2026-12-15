# R060. Los signos de las potencias y el balance relativo

**Cálculo exacto y argumento de campos libres.** Seguimos el giro derecho
de [R058](orbit-twist.md), sin desplazamiento adicional. Se estudian
los dos pegados y ambas elecciones de signo en los espinores.
La [prueba](../tests/test_orbit_twist.py) usa aritmética entera y racional.
El balance se refiere al cambio respecto al sector sin giro. Suponemos
que la teoría de partida ya equilibra los niveles de ambos lados.

## La red fija no hereda un signo oculto

En coordenadas fila, A representa el giro sobre la red emparejada y P
la fase cuadrática de R058. Para la potencia k hay que componer los signos
de los k pasos. Usamos

    Pₖ = Σ Aⁿ P (Aⁿ)ᵀ,   con n desde 0 hasta k−1.

La forma normal de Smith de Aᵏ−I da una base entera completa F de su
núcleo izquierdo. Los cambios de base tienen determinante ±1. Si M es
la métrica inicial, la red fija tiene matriz Q=FMFᵀ. En los dos pegados
la diagonal de FPₖFᵀ es par y su suma con la traspuesta también. El signo
es por tanto positivo para todo momento fijo, incluso en los dos planos
reales que se recuperan con el cuadrado o el cubo.

| k | Orden N de la potencia | Rango fijo | Determinante de Q | Peso bosónico h | N(h+k²v²/2) |
|---|---|---|---|---|---|
| 1 | 6 | 6 | 3 | 11/36 | 3 |
| 2 | 3 | 8 | 9 | 2/9 | 3 |
| 3 | 2 | 8 | 4 | 1/4 | 4 |
| 4 | 3 | 8 | 9 | 2/9 | 10 |
| 5 | 6 | 6 | 3 | 11/36 | 31 |

En cada fila NQ⁻¹ es entera de diagonal par. Así, para cualquier momento
del dual fijo, N veces la mitad de su cuadrado es entero. Es importante
usar el dual del núcleo completo, no solo el bloque izquierdo de E₆.

## Dos acciones en los espinores

En el orden eje externo, plano de media vuelta, plano simétrico y plano
antisimétrico, los vectores de giro son v=(0,±3,1,2)/6. Dan la misma
acción sobre vectores. Para el espinor de peso s, con cuatro componentes
±1/2 y un número par de signos negativos, la fase es exp(2πi k v·s).
Al cambiar la elección se multiplica por (−1)ᵏ. Para k de uno a seis
quedan respectivamente 2, 4, 4, 4, 2 y 8 pesos invariantes en ambos
casos. Los del primer paso son conjuntos distintos.

La reflexión en la primera raíz de R056 invierte una dirección del plano
de media vuelta. En la red completa conmuta con A. Con el mismo convenio
triangular que en R058, el signo de su conmutador es trivial, aunque su
propio cuadrado tiene signo no trivial en algunos momentos. Esto último
impide tratar ese levantamiento como una involución. En los fermiones
también reflejamos una dirección externa. En los pesos se invierten así
los dos primeros signos. Se conserva la quiralidad de ocho dimensiones
y se invierte la helicidad externa. Esta correspondencia no identifica
los espectros a helicidad fija.

Además, en la elección de campos de R057 el primer fermión complejo
tiene momento z=p+q. El primer plano sigue separado en R058 y gira media
vuelta. Por tanto el campo desnudo adquiere signo menos con ambas elecciones.
Sobrevivir a la condición de R054 no basta para sobrevivir como campo
derecho aislado a esta nueva proyección.

## Balance de niveles

Cada bosón complejo con parte fraccionaria θ de kv aporta θ(1−θ)/2
al cambio de peso del vacío. Se obtiene restando al valor regularizado
de las dos series de modos θ y 1−θ el valor sin giro, usando
ζ(−1,a)=−(a²−a+1/6)/2 y el factor de energía cero 1/2.
En la descripción fermiónica bosonizada el cambio de peso es

    ((s+kv)²−s²)/2 = k v·s + k²v²/2.

Usamos kv sin reducir en esta fórmula. La columna final mide una
congruencia, no la energía mínima. Nkv tiene entradas enteras de suma
par, de modo que el término lineal multiplicado por N es entero para
pesos enteros y semienteros uniformes. Las excitaciones bosónicas cambian
en múltiplos de 1/N. Con la prueba del dual fijo y la última columna se
obtiene la condición relativa en las cinco potencias.

**Límite.** Falta construir las trazas con inserciones y verificar las
fases modulares entre sectores distintos. Estas congruencias no fijan
el intercepto absoluto, la anomalía de la teoría inicial ni la existencia
de un estado físico compuesto que contenga z.
