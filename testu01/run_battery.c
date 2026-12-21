/* run_battery GEN NSTREAMS BATTERY : GEN 1 MLCG-leap, 2 MRG32k3a, 3 Philox4x32-10;
   NSTREAMS streams (ranks 0..P-1) interleaved; BATTERY small | crush | big */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unif01.h"
#include "bbattery.h"
void gb_init(int gen, int nstreams);
double gb_u01(void);
static double u01(void) { return gb_u01(); }
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: run_battery GEN NSTREAMS small|crush|big\n"); return 1; }
    int gen = atoi(argv[1]), ns = atoi(argv[2]);
    const char *names[] = {"", "MLCG-leap", "MRG32k3a", "Philox4x32-10"};
    char name[128]; snprintf(name, sizeof name, "%s, %d interleaved stream(s)", names[gen], ns);
    gb_init(gen, ns);
    unif01_Gen *g = unif01_CreateExternGen01(name, u01);
    if (!strcmp(argv[3], "small")) bbattery_SmallCrush(g);
    else if (!strcmp(argv[3], "crush")) bbattery_Crush(g);
    else bbattery_BigCrush(g);
    unif01_DeleteExternGen01(g);
    return 0;
}
