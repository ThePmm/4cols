/* Harness um das unveränderte Programm discharge.c: Outlets eines Cartwheels auswerten.
 *
 * Die Datei bindet die veröffentlichte Quelle ein und benennt nur deren main um.
 * Sie liest Axles von der Standardeingabe und gibt je Speiche die Nummern der
 * Outlets aus, die ReadOutlets und OutletForced des Programms als erzwungen
 * melden. Damit lässt sich die Entladung, die das Programm rechnet, mit einer
 * unabhängigen Rechnung an Triangulierungen vergleichen (siehe v19_entladung.py).
 *
 * Eingabe je Axle: Grad d, danach 5d Paare (untere Grenze, obere Grenze).
 * Ausgabe je Speiche: "RES <Axle> <Speiche> <Nummern...>", danach
 * "PERM <Axle> <Anzahl>" mit der Zahl der Outlets, die erlaubt und nicht
 * erzwungen sind. Bei vollständig bestimmten Graden ist diese Zahl 0.
 */
#define main discharge_main
#include "data/steinberger_discharge.c"
#undef main

int
main(int argc, char **argv)
{
   static tp_outlet outlets[MAXVAL + 1][MAXOUTLETS];
   static int nouts[MAXVAL + 1], loaded[MAXVAL + 1];
   static tp_axle A, T0;
   int d, i, x, k, idx, open;

   if (argc != 2) {
      (void) fprintf(stderr, "Aufruf: %s <Regeldatei>\n", argv[0]);
      return 2;
   }
   (void) strcpy(RULEFILE, argv[1]);
   for (idx = 0; scanf("%d", &d) == 1; idx++) {
      if (d < 5 || d > MAXVAL)
	 return 3;
      A.low[0] = A.upp[0] = d;
      for (i = 1; i <= 5 * d; i++)
	 if (scanf("%d%d", &A.low[i], &A.upp[i]) != 2)
	    return 4;
      if (!loaded[d]) {
	 /* Wie im Hauptprogramm: Outlets zum trivialen Axle des Grades d. */
	 T0.low[0] = T0.upp[0] = d;
	 for (i = 1; i <= 5 * d; i++) {
	    T0.low[i] = 5;
	    T0.upp[i] = INFTY;
	 }
	 nouts[d] = ReadOutlets(&T0, outlets[d]);
	 loaded[d] = 1;
      }
      open = 0;
      for (x = 1; x <= d; x++) {
	 (void) printf("RES %d %d", idx, x);
	 for (k = 0; k < nouts[d]; k++) {
	    if (OutletForced(&A, &outlets[d][k], x))
	       (void) printf(" %d", outlets[d][k].number);
	    else if (OutletPermitted(&A, &outlets[d][k], x))
	       open++;
	 }
	 (void) printf("\n");
      }
      (void) printf("PERM %d %d\n", idx, open);
   }
   return 0;
}
