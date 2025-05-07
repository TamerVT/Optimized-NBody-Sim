# Optimizations

Here we can add possible optimizations we should look into and are too lazy to implement right away or are not sure of the benefits.

## Structs of Arrays
https://en.wikipedia.org/wiki/AoS_and_SoA

We should probably move to SoA in order to simplify packed operations.

## Batching
Tree traversals are quite hard to parallelize as it's recursive. We don't know a priori which nodes satisfy the predicate. Thus we should create a buffer of nodes that satisfy the predicate (s/d < θ) and process them in batches.

## Tree traversals
https://engineering.purdue.edu/~milind/docs/pact13.pdf
https://engineering.purdue.edu/plcl/simtree/

We traverse the tree often. If we can exploit this, we probably are much faster.
E.g. we could try to traverse the tree only once for four very close points, where we can assume that the recursive condition matches very often. (packet oriented SIMD).

Morton order: *The resulting ordering can equivalently be described as the order one would get from a depth-first traversal of a quadtree or octree.* [Morton order](https://en.wikipedia.org/wiki/Z-order_curve)

### Point Blocking

This mainly helps with cache locality and eviction.

If a traversal get too large for cache, point sorting doesn't suffice anymore.
We no longer execute a traversal to completion in order to not evict data a subsequent traversal will reuse.

We need blocks of points (how large should a block be?) that are near each other.

```cpp
TreeNode root;
Set<Point> points;

for (Block block : points) {
    recurse(block, root);
}

void recurse(Block block, TreeNode n) {
    Block nextBlock = new Block();

    for (Point p : block) {
        if (truncate(p, n)) {
            updatePoint(p, n);
            continue;
        }
        nextBlock.add(p);
    }

    if (!nextBlock.isEmpty()) {
        recurse(nextBlock, n.child1);
        recurse(nextBlock, n.child2);
    }
}
```

We need to figure out how to split blocks. Thankfully we already have the octree where children of the same parent satisfy this property. There are 8 children per node, so we can have a block of these 8 bodies for AVX512 or two blocks of 4 bodies for AVX. (assuming double precision)

```cpp
// S is the vector size

void processVec(Block block, Block nextBlock, int si, TreeNode n, int mask) {
    m128 vecValid;
    truncateVec(block, si, n, vecValid);
    updatePointVec(block, si, n, vecValid);
    mask = mm_movemask_ps(vecValid) & mask;

    if (mask & 0x1) nextBlock.add(block, si);
    if (mask & 0x2) nextBlock.add(block, si + 1);
    if (mask & 0x4) nextBlock.add(block, si + 2);
    if (mask & 0x8) nextBlock.add(block, si + 3);
}

void recurse(Block block, TreeNode n) {
    Block nextBlock = new Block();
    int si = 0;

    for (; si < block.size - S + 1; si += S) {
        processVec(block, nextBlock, si, n, 0xF);
    }

    int mask = getValidMask(si, block.size);

    if (mask > 1) {
        processVec(block, nextBlock, si, n, mask);
    } else if (mask == 1) {
        processPoint(block, nextBlock, si, n);
    }

    if (!nextBlock.isEmpty()) {
        recurse(nextBlock, n.child1);
        recurse(nextBlock, n.child2);
    }

    nextBlock.copyUp(block);
}
```

Iterate according to 3D Morton order: https://en.wikipedia.org/wiki/Z-order_curve
https://johnsietsma.com/2019/12/05/morton-order-introduction/

> In my first implementation I used Hilbert curves. They guarantee each array index will be a next-door neighbour node, but they are reasonably complex to calculate. Morton order guarantees the 8 children of a node will be contiguous, but there may be discontinuities between those blocks.

-> exactly what we need

Maybe we should create a linear array of bodies after building the tree, according to a DFS traversal. This increases memory overhead, but also improves locality when we process this array sequentially.
**Problem**: how to return results in same order as input? Can we decide how to handle it or do we need another return array that we build from the input bodies and tree?


### Traversal Splicing

https://dl.acm.org/doi/pdf/10.1145/2384616.2384643

Alternative to point blocking. More complicated.

Has more potential for speedup according to the paper. Using SIMD + Blocking + Splicing can yield upt to a 6x speedup.

TODO

## Data Types
Are floats enough? Maybe only some doubles are needed.

## Tree construction
There might be approaches to construct the tree in a vectorization-friendly way: https://link.springer.com/chapter/10.1007/978-3-642-33078-0_6.

Inherently sequential?
https://github.com/attcs/Octree?tab=readme-ov-file
https://medium.com/@fatlip/cuda-quadtree-octree-72e65216866c
https://github.com/bartofzo/NativeTrees
