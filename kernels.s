// Leaf functions only. Darwin reserves x18 and requires preservation of d8-d15.
.text
.globl _dot
_dot:
    cmp x2, #16
    b.lo Lshort
    ldp q0, q1, [x0]
    ldp q2, q3, [x0, #32]
    ldp q4, q5, [x0, #64]
    ldp q6, q7, [x0, #96]
    ldp q16, q17, [x1]
    ldp q18, q19, [x1, #32]
    ldp q20, q21, [x1, #64]
    ldp q22, q23, [x1, #96]
    fmul v0.2d, v0.2d, v16.2d
    fmul v1.2d, v1.2d, v17.2d
    fmul v2.2d, v2.2d, v18.2d
    fmul v3.2d, v3.2d, v19.2d
    fmul v4.2d, v4.2d, v20.2d
    fmul v5.2d, v5.2d, v21.2d
    fmul v6.2d, v6.2d, v22.2d
    fmul v7.2d, v7.2d, v23.2d
    sub x2,x2,#16
    b Ladvance
.p2align 5
Lblock:
    ldp q16, q17, [x0]
    ldp q18, q19, [x0, #32]
    ldp q20, q21, [x0, #64]
    ldp q22, q23, [x0, #96]
    ldp q24, q25, [x1]
    ldp q26, q27, [x1, #32]
    ldp q28, q29, [x1, #64]
    ldp q30, q31, [x1, #96]
    fmla v0.2d, v16.2d, v24.2d
    fmla v1.2d, v17.2d, v25.2d
    fmla v2.2d, v18.2d, v26.2d
    fmla v3.2d, v19.2d, v27.2d
    fmla v4.2d, v20.2d, v28.2d
    fmla v5.2d, v21.2d, v29.2d
    fmla v6.2d, v22.2d, v30.2d
    fmla v7.2d, v23.2d, v31.2d
Ladvance:
    add x0,x0,#128
    add x1,x1,#128
    subs x2,x2,#16
    b.hs Lblock
    add x2,x2,#16
    fadd v0.2d,v0.2d,v4.2d
    fadd v1.2d,v1.2d,v5.2d
    fadd v2.2d,v2.2d,v6.2d
    fadd v3.2d,v3.2d,v7.2d
    fadd v0.2d,v0.2d,v2.2d
    fadd v1.2d,v1.2d,v3.2d
    fadd v0.2d,v0.2d,v1.2d
    b Lpairs
Lshort:
    movi v0.2d,#0
Lpairs:
    cmp x2,#2
    b.lo Llast
    ldr q1,[x0],#16
    ldr q2,[x1],#16
    fmla v0.2d,v1.2d,v2.2d
    sub x2,x2,#2
    b Lpairs
Llast:
    faddp d0,v0.2d
    cbz x2,Ldone
    ldr d1,[x0]
    ldr d2,[x1]
    fmadd d0,d1,d2,d0
Ldone:
    ret

// Stable LSD radix sort over binary64. Arguments: data, index, scratch,
// count, histogram[256], keys, initialize_index. Returns -1 for NaN/Inf.
.globl _order
_order:
    mov x7,#0
    mov x8,#0
    mov x9,#0x7ff0000000000000
Lkeys:
    ldr x10,[x0,x7,lsl #3]
    and x11,x10,x9
    cmp x11,x9
    b.eq Lbad
    tst x10,#0x7fffffffffffffff
    csel x10,xzr,x10,eq
    asr x11,x10,#63
    orr x11,x11,#0x8000000000000000
    eor x10,x10,x11
    str x10,[x5,x7,lsl #3]
    cmp x7,#0
    csel x12,x10,x12,eq
    eor x11,x10,x12
    orr x8,x8,x11
    cbz x6,Lkeep
    str w7,[x1,x7,lsl #2]
Lkeep:
    add x7,x7,#1
    cmp x7,x3
    b.lo Lkeys
    mov x6,x1
    mov x7,#0
Ldigit:
    tst x8,#255
    b.eq Lskip
    movi v0.2d,#0
    mov x9,x4
    mov x10,#32
Lclear:
    stp q0,q0,[x9],#32
    subs x10,x10,#1
    b.ne Lclear
    add x9,x5,x7
    mov x10,x3
Lhist:
    ldrb w11,[x9],#8
    ldr w12,[x4,x11,lsl #2]
    add w12,w12,#1
    str w12,[x4,x11,lsl #2]
    subs x10,x10,#1
    b.ne Lhist
    mov x9,#0
    mov w10,#0
Lprefix:
    ldr w11,[x4,x9,lsl #2]
    str w10,[x4,x9,lsl #2]
    add w10,w10,w11
    add x9,x9,#1
    cmp x9,#256
    b.lo Lprefix
    add x9,x5,x7
    mov x10,#0
Lscatter:
    ldr w11,[x1,x10,lsl #2]
    add x12,x9,x11,lsl #3
    ldrb w12,[x12]
    ldr w13,[x4,x12,lsl #2]
    add w14,w13,#1
    str w14,[x4,x12,lsl #2]
    str w11,[x2,x13,lsl #2]
    add x10,x10,#1
    cmp x10,x3
    b.lo Lscatter
    mov x9,x1
    mov x1,x2
    mov x2,x9
Lskip:
    add x7,x7,#1
    lsr x8,x8,#8
    cbnz x8,Ldigit
    cmp x1,x6
    b.eq Lok
Lcopy:
    ldr w9,[x1],#4
    str w9,[x6],#4
    subs x3,x3,#1
    b.ne Lcopy
Lok:
    mov x0,#0
    ret
Lbad:
    mov x0,#-1
    ret

// data, sorted indices, doubled centered ranks, n, tie moments.
// Accumulate falling factorials of orders 2 and 3, plus distinct count.
.globl _midranks
_midranks:
    mov x5,#0
    mov x6,#0
    mov x7,#0
    mov x8,#0
Lgroup:
    ldr w9,[x1,x5,lsl #2]
    ldr d0,[x0,x9,lsl #3]
    mov x10,x5
Lscan:
    add x10,x10,#1
    cmp x10,x3
    b.hs Lend
    ldr w9,[x1,x10,lsl #2]
    ldr d1,[x0,x9,lsl #3]
    fcmp d0,d1
    b.eq Lscan
Lend:
    sub x11,x10,x5
    sub x12,x11,#1
    mul x12,x12,x11
    add x6,x6,x12
    sub x11,x11,#2
    madd x7,x12,x11,x7
    add x8,x8,#1
    add x11,x5,x10
    sub x11,x11,x3
    scvtf d0,x11
Lrank:
    ldr w9,[x1,x5,lsl #2]
    str d0,[x2,x9,lsl #3]
    add x5,x5,#1
    cmp x5,x10
    b.lo Lrank
    cmp x5,x3
    b.lo Lgroup
    stp x6,x7,[x4]
    str x8,[x4,#16]
    ret

// Gather centered y ranks in (x,y) order and count joint ties.
.globl _gather
_gather:
    mov x5,#0
    mov x6,#0
    mov x7,#0
    fmov d2,xzr
    mov x10,#0
Ltake:
    ldr w8,[x1,x5,lsl #2]
    ldr d0,[x0,x8,lsl #3]
    ldr d1,[x2,x8,lsl #3]
    fcvtzs x9,d1
    str x9,[x4,x5,lsl #3]
    fcmp d0,d2
    ccmp x9,x10,#0,eq
    csel x6,x6,xzr,eq
    add x7,x7,x6
    add x6,x6,#1
    fmov d2,d0
    mov x10,x9
    add x5,x5,#1
    cmp x5,x3
    b.lo Ltake
    mov x0,x7
    ret
