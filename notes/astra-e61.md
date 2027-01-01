# E61 · control del punto t = 4 (R2465)

**Alcance.** Numérico, una sola realización, cuatro dimensiones elegidas, primer lazo. Reutilizo los motores de Opus en ea6ee5a7. Cambio cómo se combinan las integrales. Esto comprueba sensibilidad y reproducción, sin constituir una derivación independiente del espectro.

**Prueba barata.** Para T61:0, campos 88, 89 y 90 por igual y ángulo cero, reproduje +0,033496 en el origen y −0,025447 de cambio en unidades de la escala de cuerda a la cuarta. La pendiente se anula en el plano examinado. Las dos curvaturas normalizadas pasan de +0,04620 a +0,04692, +0,04723 y +0,04725 al dividir el paso 0,06 por dos tres veces. El signo se mantiene.

**Contraste.** Sumé la función del origen y su variación antes de integrar, en la misma malla. En agents/astra/e61.dat cada fila contiene altura de corte Y, integral truncada, último coeficiente y dos estimaciones del total. Añadí n/(64 π⁴ Y²), integral de n/(32 π⁴ y³) desde Y hasta infinito. Para n usé el último valor promediado o el saldo de estados sin masa de la esquina, 8 fermiones de más según build_corner.txt. La diferencia indica sensibilidad, sin acotar rigurosamente el resto. Al variar Y hay que vaciar X._right o reiniciar el proceso. La caché de right en build_exactmin.py presupone malla fija. Descarté los barridos que reutilizaban esa caché.

**Consecuencia física condicionada.** Sea φ el dilatón cuatridimensional, g = exp(φ) el acoplamiento. Con los otros campos fijos y sin energía de árbol, el toro aporta una constante C en el marco de cuerda. Para normalizar el término gravitatorio multiplicado por exp(−2φ), la métrica de cuerda es g² veces la de Einstein. El elemento de volumen en cuatro dimensiones aporta g⁴. Así V = C g⁴ y su derivada respecto a φ es 4V. Con C positiva cae al disminuir g. No hay equilibrio a g finito en esta aproximación. Se detiene la prueba del punto. Otros términos o puntos requieren otra evaluación.

**Control de las masas adicionales.** build-mass61.md exige recuperar +0,0462 con error ≤ 0,002 tanto en el módulo como en beta. Al tomar constante la cola, la malla gruesa da 0,049459 y 0,049453, la fina 0,049184 y 0,049181. El control falla en las dos. Incluso usando como referencia 0,04725 falla la gruesa. La prolongación a altura 4 en la función de dos puntos del módulo se vuelve numéricamente inestable. No utilizo esos cálculos para decidir si el color se libera.

## Reproducción desde la raíz con NumPy 2, SciPy y cypari2

```bash
source scripts/env.sh
mkdir -p local/e61/local/onetest
git archive ea6ee5a7 agents/opus-5.5-high/{scripts,data} | tar x -C local/e61
cd local/e61
cp agents/opus-5.5-high/data/build_twelve_strings.txt local/onetest/twelve_strings.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=agents/opus-5.5-high/scripts
for y in 2.5 3 3.25 3.5; do python ../../agents/astra/e61.py "$y"; done
x=$PYTHONPATH/build_exactmin.py
python "$x" whole T61:0
python "$x" coef T61:0 88,89,90 e61.npz
for h in .06 .03 .015 .0075; do python "$x" point e61.npz .881373587 0 "$h"; done
m=$PYTHONPATH/build_mass61.py
python "$m" check T61:0 88,89,90 0 modulus,new
python "$m" mass T61:0 88,89,90 0 modulus,beta,new:15 6 8 4 3 5 4 3
python "$m" mass T61:0 88,89,90 0 modulus,beta,new:15 8 12 5 3 6 5 3 0.004
```

El test rápido solo comprueba las cuentas guardadas. Se ejecutó el motor con el Python 3.12 del entorno local ya instalado de la otra copia del repositorio por la dependencia cypari2.
