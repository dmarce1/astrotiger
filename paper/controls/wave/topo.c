#include <hwloc.h>

int main(int argc, char **argv) {
    hwloc_topology_t topo;
    hwloc_bitmap_t cpus = hwloc_bitmap_alloc();
    if (argc != 2 || hwloc_topology_init(&topo) || hwloc_topology_load(topo) ||
        hwloc_get_cpubind(topo, cpus, HWLOC_CPUBIND_PROCESS) ||
        hwloc_topology_restrict(topo, cpus, 0) ||
        hwloc_topology_export_xml(topo, argv[1], 0)) return 1;
    hwloc_topology_destroy(topo);
    hwloc_bitmap_free(cpus);
    return 0;
}
