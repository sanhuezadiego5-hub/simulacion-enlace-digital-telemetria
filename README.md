SIMULACIÓN DEL ENLACE DIGITAL DE TELEMETRÍA

Entorno de ejecución comprobado: MATLAB R2025b en Windows.
No requiere Communications Toolbox ni Statistics and Machine Learning Toolbox.

EJECUCIÓN
1. Extraer el paquete en una carpeta con permisos de escritura.
2. Abrir MATLAB y seleccionar esa carpeta como carpeta actual.
3. Ejecutar: simulacion_enlace

La ejecución usa rng(20261130,'twister'), genera 484 millones de bits para las
curvas ideales y otros 20 167 680 bits útiles para comprobar los filtros RRC.
El tiempo medido en este equipo fue de unos 105 segundos, sin contar el inicio.
El programa borra las variables del espacio de trabajo y cierra las figuras.
Los archivos de resultados se regeneran en la misma carpeta.

ARCHIVOS
simulacion_enlace.m      Código MATLAB completo con funciones locales.
resultados_ber.csv       Conteos de bits y errores, teoría e intervalos.
umbrales.csv            Umbrales analíticos para BER de 1e-6.
resultados_rrc.csv       Prueba con filtros RRC y energía residual de ISI.
resultados.mat          Variables numéricas en formato MATLAB.
ejecucion_matlab.log    Registro de la ejecución real.
figuras/                Cinco figuras utilizadas en el informe.

CONVENCIONES
Modulación 1 = BPSK, 2 = QPSK, 3 = 16-QAM.
Es = 1. Eb = Es/log2(M). Eb/N0 se expresa en dB.
Los intervalos son Wilson al 95% con errores observados; si hay cero errores,
el extremo superior es el límite unilateral exacto al 95%.
Para 16-QAM la aproximación binomial se interpreta con la salvedad de posible
correlación entre bits de un mismo símbolo, explicada en el informe.

CONFIGURACIÓN RECOMENDADA
QPSK Gray coherente, Rb = 100 kbit/s, Rs = 50 kbaud, Eb/N0 = 11 dB.
Escenario inicial: banda disponible 80 kHz, alpha = 0.20, banda nominal 60 kHz.
Escenario modificado: banda disponible 56 kHz, alpha = 0.10, banda nominal 55 kHz.
Los presupuestos de banda y Eb/N0 son elecciones propuestas para el estudio.
El modelo supone AWGN y sincronización perfecta. La banda de filtros finitos
debe contrastarse con una máscara espectral antes de implementar el enlace.
