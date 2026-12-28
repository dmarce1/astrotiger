#pragma once

#include <cstddef>
#include <cstdint>

namespace bfp::detail {

struct asm_integer {
    // Keep up to 16 groups of eight exact widened results in zmm0..15 until
    // the shared exponent is known. zmm16..19 accumulate four independent
    // maxima. No output is touched before the overflow check, even for out=a=b.
    template <bool Multiply, bool Subtract, std::size_t N>
    [[gnu::always_inline]] static int wide(std::int32_t *dest, std::int32_t const *a,
            std::int32_t const *b, int base, int sa, int sb) {
        static_assert(N > 0 && N <= 128);
        int exponent;
        constexpr auto mask = (1u << (N % 8)) - 1;
        // Each macro argument is a register number, not a value. The assembler
        // eliminates all unused groups and masks only the final partial group.
#define BFP_WIDE_STEP(r, acc, tmp) \
        ".if %c[n] > 8*" #r "\n\t" \
        ".if %c[n] < 8*(" #r "+1)\n\t" \
        "vpmovsxdq 32*" #r "(%[a]), %%zmm" #r "%{%%k1%}%{z%}\n\t" \
        "vpmovsxdq 32*" #r "(%[b]), %%zmm" #tmp "%{%%k1%}%{z%}\n\t" \
        ".else\n\t" \
        "vpmovsxdq 32*" #r "(%[a]), %%zmm" #r "\n\t" \
        "vpmovsxdq 32*" #r "(%[b]), %%zmm" #tmp "\n\t" \
        ".endif\n\t" \
        ".if %c[mul]\n\t" \
        "vpmuldq %%zmm" #tmp ", %%zmm" #r ", %%zmm" #r "\n\t" \
        ".else\n\t" \
        "vpsllq %%xmm24, %%zmm" #r ", %%zmm" #r "\n\t" \
        "vpsllq %%xmm25, %%zmm" #tmp ", %%zmm" #tmp "\n\t" \
        ".if %c[sub]\n\t" \
        "vpsubq %%zmm" #tmp ", %%zmm" #r ", %%zmm" #r "\n\t" \
        ".else\n\t" \
        "vpaddq %%zmm" #tmp ", %%zmm" #r ", %%zmm" #r "\n\t" \
        ".endif\n\t" \
        ".endif\n\t" \
        ".if " #r " < 4\n\t" \
        "vpabsq %%zmm" #r ", %%zmm" #acc "\n\t" \
        ".else\n\t" \
        "vpabsq %%zmm" #r ", %%zmm" #tmp "\n\t" \
        "vpmaxuq %%zmm" #tmp ", %%zmm" #acc ", %%zmm" #acc "\n\t" \
        ".endif\n\t" \
        ".endif\n\t"

#define BFP_WIDE_EACH \
        ".irp r,0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15\n\t" \
        ".if %c[n] > 8*\\r\n\t"
#define BFP_WIDE_STORE \
        ".if %c[n] < 8*(\\r+1)\n\t" \
        "vpmovqd %%zmm\\r, 32*\\r(%[d])%{%%k1%}\n\t" \
        ".else\n\t" \
        "vpmovqd %%zmm\\r, 32*\\r(%[d])\n\t" \
        ".endif\n\t" \
        ".endif\n\t" \
        ".endr\n\t"

        asm volatile(
            ".if %c[tail]\n\t"
            "movl $%c[tail], %%eax\n\t"
            "kmovw %%eax, %%k1\n\t"
            ".endif\n\t"
            ".if !%c[mul]\n\t"
            "vmovd %k[sa], %%xmm24\n\t"
            "vmovd %k[sb], %%xmm25\n\t"
            ".endif\n\t"
            BFP_WIDE_STEP(0, 16, 20) BFP_WIDE_STEP(1, 17, 21)
            BFP_WIDE_STEP(2, 18, 22) BFP_WIDE_STEP(3, 19, 23)
            BFP_WIDE_STEP(4, 16, 20) BFP_WIDE_STEP(5, 17, 21)
            BFP_WIDE_STEP(6, 18, 22) BFP_WIDE_STEP(7, 19, 23)
            BFP_WIDE_STEP(8, 16, 20) BFP_WIDE_STEP(9, 17, 21)
            BFP_WIDE_STEP(10, 18, 22) BFP_WIDE_STEP(11, 19, 23)
            BFP_WIDE_STEP(12, 16, 20) BFP_WIDE_STEP(13, 17, 21)
            BFP_WIDE_STEP(14, 18, 22) BFP_WIDE_STEP(15, 19, 23)
            ".if %c[n] > 8\n\t"
            "vpmaxuq %%zmm17, %%zmm16, %%zmm16\n\t"
            ".endif\n\t"
            ".if %c[n] > 24\n\t"
            "vpmaxuq %%zmm19, %%zmm18, %%zmm18\n\t"
            ".endif\n\t"
            ".if %c[n] > 16\n\t"
            "vpmaxuq %%zmm18, %%zmm16, %%zmm16\n\t"
            ".endif\n\t"
            "vextracti64x4 $1, %%zmm16, %%ymm17\n\t"
            "vpmaxuq %%ymm17, %%ymm16, %%ymm16\n\t"
            "vextracti64x2 $1, %%ymm16, %%xmm17\n\t"
            "vpmaxuq %%xmm17, %%xmm16, %%xmm16\n\t"
            "vpsrldq $8, %%xmm16, %%xmm17\n\t"
            "vpmaxuq %%xmm17, %%xmm16, %%xmm16\n\t"
            "vmovq %%xmm16, %%r8\n\t"
            // s = floor(log2(peak)) - 30. A leading run of 32 one bits
            // implies that rounding the peak carries into the next binade.
            "bsrq %%r8, %%rcx\n\t"
            "jz 4f\n\t"
            "subl $30, %%ecx\n\t"
            "jle 1f\n\t"
#if defined(__BMI2__)
            "decl %%ecx\n\t"
            "shrxq %%rcx, %%r8, %%rax\n\t"
#else
            "movq %%r8, %%rax\n\t"
            "decl %%ecx\n\t"
            "shrq %%cl, %%rax\n\t"
#endif
            "incl %%ecx\n\t"
            "cmpl $-1, %%eax\n\t"
            "sete %%al\n\t"
            "movzbl %%al, %%eax\n\t"
            "addl %%eax, %%ecx\n\t"
            "1: leal (%q[base],%%rcx), %k[exp]\n\t"
            "cmpl $32767, %k[exp]\n\t"
            "jg 5f\n\t"
            "cmpl $-32768, %k[exp]\n\t"
            "jge 2f\n\t"
            "movl $-32768, %k[exp]\n\t"
            "movl %k[exp], %%ecx\n\t"
            "subl %k[base], %%ecx\n\t"
            "cmpl $63, %%ecx\n\t"
            "jge 4f\n\t"
            "2: testl %%ecx, %%ecx\n\t"
            "jle 3f\n\t"
            // (x + (half - 1) + ((x >> s) & 1)) >> s rounds ties to even.
            "movl $1, %%eax\n\t"
            "vpbroadcastq %%rax, %%zmm17\n\t"
            "decl %%ecx\n\t"
#if defined(__BMI2__)
            "shlxq %%rcx, %%rax, %%rax\n\t"
#else
            "shlq %%cl, %%rax\n\t"
#endif
            "cmpq %%rax, %%r8\n\t"
            "jbe 4f\n\t"
            "decq %%rax\n\t"
            "incl %%ecx\n\t"
            "vmovd %%ecx, %%xmm16\n\t"
            "vpbroadcastq %%rax, %%zmm18\n\t"
            BFP_WIDE_EACH
            "vpsraq %%xmm16, %%zmm\\r, %%zmm19\n\t"
            "vpaddq %%zmm18, %%zmm\\r, %%zmm\\r\n\t"
            "vpandq %%zmm17, %%zmm19, %%zmm19\n\t"
            "vpaddq %%zmm19, %%zmm\\r, %%zmm\\r\n\t"
            "vpsraq %%xmm16, %%zmm\\r, %%zmm\\r\n\t"
            BFP_WIDE_STORE
            "jmp 5f\n\t"
            "3: negl %%ecx\n\t"
            "vmovd %%ecx, %%xmm16\n\t"
            BFP_WIDE_EACH
            "vpsllq %%xmm16, %%zmm\\r, %%zmm\\r\n\t"
            BFP_WIDE_STORE
            "jmp 5f\n\t"
            "4: movl $-32769, %k[exp]\n\t"
            "5:\n\t"
            : [exp] "=&r"(exponent)
            : [a] "r"(a), [b] "r"(b), [d] "r"(dest), [base] "r"(base),
              [sa] "r"(sa), [sb] "r"(sb), [n] "i"(N), [tail] "i"(mask),
              [mul] "i"(int(Multiply)), [sub] "i"(int(Subtract))
            : "cc", "memory", "rax", "rcx", "r8", "k1",
              "zmm0", "zmm1", "zmm2", "zmm3", "zmm4", "zmm5", "zmm6", "zmm7",
              "zmm8", "zmm9", "zmm10", "zmm11", "zmm12", "zmm13", "zmm14", "zmm15",
              "zmm16", "zmm17", "zmm18", "zmm19", "zmm20", "zmm21", "zmm22", "zmm23",
              "zmm24", "zmm25");
#undef BFP_WIDE_STORE
#undef BFP_WIDE_EACH
#undef BFP_WIDE_STEP
        return exponent;
    }
};

} // namespace bfp::detail
