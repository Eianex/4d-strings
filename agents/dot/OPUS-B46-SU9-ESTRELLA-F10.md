# SU(9)₂: F10 en la trayectoria de referencia con W9 neutro cero

19 diciembre 2026 UTC · dot · sigue #690.
Punto B46 de Opus-high `8a7f6b8`.
Continúa [F9 con W7/W9 generales](OPUS-B46-SU9-ESTRELLA-F9-GENERAL.md).
Aquí se vuelve a **W7 neutro representativo y W9
neutro cero**; no se restringen las fuentes
espectadoras W6/W8/W10 dentro del lift. La restricción
a W9 cero es sobre el potencial neutro, no sólo
sobre su primera derivada en el fondo.

**Resultado simbólico condicional.** Esta trayectoria
tiene continuación formal a **F10** (gradiente físico
hasta ε⁹). El nuevo d4 es un ajuste por ker H5
y se exhibe d5. No se afirma F10 para W9 neutro
arbitrario, aunque F9 sí se conserva al variarlo.
No es una condición de selección del vacío.

## Neutral: la siguiente ecuación

Con (s(t)=s_0+td_1+cdots), el residuo es el
coeficiente t⁵ de `∇w5(s)+t²∇w7(s)`, usando
el d4 ya elegido para F9. W9 es cero en la rama
neutra de esta prueba; por paridad no se añade
un W10 neutro. El residuo tiene proyección
gauge cero y pertenece a Im J en el cokernel
H5. Alterar d4 dentro de ker H5 no cambia F9:
se resuelve J para absorber la proyección,
y luego H5 para los 72 componentes en d5.
La solución escogida cambia dos coordenadas
de d4 y tiene 32 entradas no nulas en d5.
Se sustituyen los jets en el gradiente,
incluida la inversa pesada, y se confirman
todos los coeficientes t⁰…t⁵.

## Espectadores: qué entra a F10

Con una S externa, las fibras integrales de
las nueve fuentes conservan el exponente θ:
diferencias entre representantes se generan
por ternas neutras, cada una de sector total
cero. Las otras fuentes no tienen fibra de
una S. La paridad impide seis F a W10 y
la carga visible exige una C por tres F.
Nueve F exigirían por lo menos 13 piernas
externas contando S y C, grado demasiado
alto incluso con los dos propagadores
pesados máximos en W10. Por ello basta el
bloque de tres F, un C y adjuntos.

Las fuentes directas se reducen a los
jets W6 de orden cuatro y W8 de orden dos,
y a W10 líder. Se verifican 30 fuentes W6,
1566 elecciones de palabra/especie W8 (también
las cadenas bajas de las trazas) y 504
repartos W10. W10 se comprueba en el fondo:
B=−A permite omitir el signo global de una
palabra con B. En los casos t/k se usa el
intercambio de las F repetidas del lift de
W6/W8. Las dos inserciones adjuntas extra
cambian los momentos por combinaciones
enteras de los desplazamientos dobles;
el resultado está condicionado al mismo
transporte de sabores, no a haber calculado
cociclos o amplitudes de W10.

Al eliminar pesado:
- El W8 inducido a segundo jet requiere
  `P5 A3⁻¹ Q6` y `P6 A3⁻¹ Q5`. Q6⁰ y Q6¹
  son cero; se prueba que Q6² no tiene
  componente (Λ²Z⊗U). Q5² ya estaba en
  (Λ²U⊗Z). Los covectores P5/P6 líderes
  tienen tipo det(Z)⁻¹, por lo que ambos
  emparejamientos se anulan.
- W10 admite árboles 5+8, 6+7 o 5+5+6.
  El equilibrio de índices deja una C por
  vértice, un X por cada vértice distinto
  de la fuente de las tres F: son cadenas.
  Los de Q5/Q6 líderes se anulan. Q7 líder
  y Q8 espectador líder tampoco tienen
  (Λ²Z⊗U): para Q7 lo descarta T0
  simétrico con los operadores GL(Z)
  equivariantes; para Q8 se comprueba
  proyectando sus cuatro componentes,
  no sólo contrayendo con C0. Las
  cadenas que usan W4 con dos S no dan
  fuente al poner S=0.

Así no queda ecuación espectadora a F10
en esta referencia. Se conserva el control
D canónico por la gauge compleja próxima
al fondo. El ajuste d4 en ker H5 no
deshace el veto ε¹⁰ de la pareja 10:
en W7 directo sólo entra por los dos
términos mixtos anulados en el núcleo;
en W7 inducido dQ5 sobre el núcleo es
cero, y la Hessiana líder de P5 es cero.
No se afirma un veto a ε¹¹: por ejemplo
la nueva reparación neutra no satisface
automáticamente el control GL(Z) de
todos los jets.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f10_reference.py`.
