#include <stdio.h>

#define ABACI_IMPLEMENTATION
#include "../src/abaci.h"

int main(int argc, const char** argv) {
  float rnd = RandomScalar(0.0f, 1.0f);
  printf("hello world %.3f\n", rnd);
}
