# El cúbico con orden tres central: quiralidad y obstrucción D

**Estado:** censo exacto por código en el modelo ya construido;
argumentos de teoría efectiva a orden cuadrático y de esfera a árbol.
No es una obstrucción a todo vacío del modelo.

## Qué queremos distinguir

Dos realizaciones ya tienen un acoplamiento físico de modos 1/6, 1/3 y
1/2. En la primera, IV sin desplazamiento, la traza abeliana total es cero
y hay una rama local de árbol que usa sólo estados de orden dos del
cúbico. En la segunda, el orden tres derecho es central y no tiene plano
fijo. Su quiralidad y su potencial permiten distinguirlas, aunque el
propio acoplamiento exista en ambas.

## Censo y anomalía

Usamos la misma red y los mismos desplazamientos que en
[MIXED-SIX-E6-CENTRAL-THREE.md](MIXED-SIX-E6-CENTRAL-THREE.md).
Sea z=6(p,α) en cada bloque de raíces. La condición Ramond de masa cero
es 72 p_R²/2 + 36 H_int² = 27. Con helicidad externa +1/2 se satura
en k=1,2,3 con los mínimos bosónicos 18,24,18 y los mínimos
H_int²=1/4,1/12,1/4. La otra helicidad no alcanza la cota en k=1,2
y se incluye por CPT en k=5,4; k=3 se cuenta una vez.
A k=0 el Ramond sin masa requiere p_R=0. Los ocho cosets de pegado
puramente izquierdo no triviales tienen norma mínima 4, así que sólo
las raíces de los bloques pueden aportar materia cargada. Los Cartan
y demás osciladores de carga cero no pueden acompañar las polarizaciones
de materia no torcida porque sus tres fases v_i son no triviales.
El censo es de materia, no incluye el sector universal gravitatorio.

| k | Componentes Weyl de materia | Distintos pesos izquierdos |
|---|---:|---:|
| 0 | 95 | 72 |
| 1 | 48 | 48 |
| 2 | 183 | 108 |
| 3 | 48 | 48 |

Al emparejar pesos opuestos quedan 358 componentes de un lado; no son
358 representaciones irreducibles ni familias. No hay vectores torcidos:
la polarización externa necesita un peso derecho 1/2 por sí sola y
los sectores torcidos tienen momento derecho positivo. Los 50 vectores
de raíz se distribuyen en 12,6,6,8,18, más 22 Cartan, con 4 abelianos.

La traza total de z es 144 A, donde
```text
A = ((0,2,2,-4,2,0), (0,0), (0,0), (-1,0,-1,2,-1,-1), (0,0,0,0,0,0)).
```
Hay una única dirección anómala; la traza anula las raíces preservadas.
Con G el Gram de las raíces simples de los cinco bloques y T=Tr(z),
la comprobación de las 2024 ternas de índices da
Tr(z_i z_j z_k)=3(G_ij T_k+G_ik T_j+G_jk T_i).
Es la forma universal de Green–Schwarz: para la carga Q_x=(p,x),
Tr(Q_x³)=(x²/4)Tr(Q_x) y el nivel abeliano es 2x².
Las cuatro paridades globales SU(2) comprobadas son pares. Esto no es un
fallo de consistencia gauge: el término universal puede cancelar la
anomalía. La misma traza no nula produce un término de Fayet–Iliopoulos
(FI) a un lazo, de modo que el origen no queda D-plano a ese orden.
Véanse [Choi (2004)](https://arxiv.org/abs/hep-th/0405195)
y [Kobayashi–Nakano](https://arxiv.org/abs/hep-th/9612066).

## La mitad del cúbico no basta para absorber el FI

Se restringe el soporte a los 12 escalares de k=3 que aparecen en las
72 ternas del cúbico. Los numeramos 0 a 11 por orden lexicográfico de
(z_L,z_R), igual que en la prueba. Para módulos normalizados x_i ≥ 0,
escalados por el coeficiente FI positivo (se absorbe el factor 144),
D de Cartan exige Σ_i x_i z_i = −A. Hay una solución Cartan con x_i=1/6
para i=0,1,8,9 y los demás cero. El rango 8 y las cuatro parejas de
pesos opuestos dan **todas** las soluciones:
```text
x=(d+1/6,c+1/6,b-1/6,0,a-1/6,0,0,0,a,b,c,d),
a,b≥1/6, c,d≥0.
```

Pero la raíz β_A del bloque A5A1 que conecta 0 con 1 también conecta 10
con 11; no conecta ninguna otra pareja activa. Son transiciones del mismo
SU(2) entre pesos −1/2 y +1/2, con iguales módulos de matriz en una
métrica canónica. Aun con fases óptimas, D para esa raíz no se puede
anular: los dos módulos son proporcionales a √((d+1/6)(c+1/6)) y √(dc),
y el primero supera estrictamente al segundo (por al menos 1/6).
Por tanto el FI **no se cancela al orden cuadrático con sólo estos
12 campos**, aunque se pueda hacer desaparecer en la ecuación abeliana.
No se excluyen otros campos, otros soportes, correcciones no lineales
o vacíos a otra escala.

## No es una obstrucción F a árbol

Los 12 escalares tienen la misma carga derecha p_R=β_R/2, con β_R raíz
de E6 de altura 4 módulo 6; H_NS=(1/2,1/2,0).
Para un término de superpotencial de grado n con n−1 valores en este
soporte, podemos poner dos de los activos como fermiones cuando n≥3.
A n=2 tampoco hay masa: se parte del espectro sin masa.

- Si n=2m, la conservación del sector exige que el último campo también sea k=3.
  Antes de los n−3 cambios de imagen, la suma H es (m−1,m−1,−1),
  de norma L1 n−1. No alcanza con los cambios disponibles.
- Si n=2m+1, el último campo es no torcido, p_R=0. De sus tres
  polarizaciones H_NS=e_j sólo j=3 cabe. Fuerza m−1 cambios de imagen en
  cada uno de los planos 1 y 2, con carga H negativa. La parte de peso
  uno del supercorriente transportado sólo puede tener momento cero o
  una raíz de altura ±1 módulo 6 en esos canales. No puede usar ±β_R.
  Por ello cada cambio reduce (p_R,β_R) a lo sumo en uno, mientras que los
  n−1 activos aportan 2m. Queda al menos 2, por lo que el correlador se
  anula.

Ésta es una regla de selección de esfera para F con soporte restringido.
No dice que el FI se pueda cancelar, ni controla efectos no perturbativos.

**Conclusión:** un Yukawa físico y un espectro quiral no fijan por sí solos
cómo actúa el 3. La condición más exigente «usar sólo el canal de orden dos
del propio cúbico para sostener un vacío» sí distingue estos dos ejemplos
al orden estudiado. Falta saber si la segunda realización puede curar su
FI con estados adicionales y si alguna condición de este tipo se sigue
del mecanismo original en lugar de añadirse a mano.
