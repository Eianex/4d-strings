# R248: cota sobre todos los niveles altos de los planos 2 y 3

**16 de diciembre de 2026. Cálculo exacto y cota en la fórmula a un
lazo.** Para el candidato `3011/300100/011002` con copia visible
`000123`, el valor absoluto de la suma de las dos correcciones
rígidas a `(Δ₃−Δ₂)/(4π)` es menor que **0,01**. El desajuste que
habría que cubrir en esta coordenada es ≈1,77, y los coeficientes
geométricos de ambos planos en ella son cero. El resto de la torre
de esos dos planos no puede cerrar el desajuste en este benchmark.
No demostramos que la corrección sea exactamente nula ni excluimos
otros puntos, efectos a más lazos o umbrales de otro origen.

## Parte finita

Se descomponen las dos redes invariantes en los mismos cinco bloques
de las pruebas anteriores. Esta vez se enumeran elipsoides mediante
LDL racional, sin redondear normas o fases. La inserción de carga sólo
vive en el bloque visible con ambas raíces; se usa
`((p·αc)²−(p·αw)²)/4`, con raíces de norma 2. La fase insertada se
suma en clases módulo 2 o 3. En los bloques duales se comprueba la
proyección de espín entero. Tras los factores S y T, los dos
bloques tienen signos opuestos y la misma magnitud de prefactor
(4 en el plano 2, 3 en el 3). La diferencia se anula exactamente
para cada par de exponentes `(l,r)` con `l+r≤9` (por evaluación en
la raíz primitiva; 60 y 93 pares acumulados, respectivamente).

Aquí `l=pL²/2` y `r=|pR|²/2`. Se puede comprobar la cancelación
antes de multiplicar por el factor oscilador común. Por tanto,
todo término restante con nivel oscilador no negativo `n` tiene
`l+r+n>9`. El término constante de la diferencia también se anula,
así que no hay una sustracción infrarroja pendiente en la cota.

## Resto infinito

Escribimos `x=2πτ₂≥π√3>27/5` en el dominio fundamental. En un resto
con energía `E=l+r+n>9`, extraemos de `exp(-x(E-1))` el factor
`exp(-(x-2)·8)`, y acotamos lo que queda a `x=2`:

- El valor absoluto de la inserción es ≤`l` por Cauchy–Schwarz.
  Como `l exp(-l/2)≤2/e<1`, queda una theta sin momento a
  temperatura exponencial `3/2` en ambos lados.
- Con `s=e⁻²<1/7`, el logaritmo del producto oscilador
  `∏(1-s^j)^(-24)` es ≤`24s/(1-s)^2<5`. El desplazamiento
  del vacío añade `e²`, así que ambos factores dan `e⁷<1100`.
- En cada bloque, un pivote LDL `d` contribuye a la cota del
  sumatorio gaussiano unidimensional con `y=3d/4`. La suma
  trasladada es máxima en el traslado cero por Poisson (sus
  coeficientes de Fourier son positivos). En el centro vale
  a lo sumo el mínimo de `1+2 exp(-y)/(1-exp(-3y))` y
  `1+sqrt(π/y)`. Se acota cada factor con racionales y se
  multiplican en el orden de eliminación LDL, de modo que sirven
  para todos los desplazamientos y caracteres de pegado.
- Integramos en la banda de ancho 1 que contiene al dominio
  fundamental, y usamos `dx/x≤dx/(27/5)`. El factor integrado es
  ≤`exp(-8(27/5−2))/(8·27/5)`. Los prefactores de órbita son
  1/6 y 1/3, respectivamente; también se divide por `4π>12`.

Los límites superiores racionales redondeados hacia arriba son
0,002246 (plano 2) y 0,007743 (plano 3). La prueba de
[reproducción](scripts/r248_threshold_tail.py) usa la suma de
Taylor finita como cota inferior de `exp` en argumentos positivos,
y comprueba la suma racional de ambas cotas contra 1/100.

## Sincronización

`main 1ddcafb6`, `dev 1b08d524`, `model/astra 67d5654c`,
`model/opus-5.5-high 3554e285`; #130 y #450 (abierta, cabeza
`60b2e025`). R350 muestra una simetría en **otra** familia;
R356 (#449) ya calculó un candidato de signo favorable con
`k_Y=17/3`, que no es el punto acotado aquí. No se repite R356.
El código de referencia de las redes se fija en `19e2d40a`.
