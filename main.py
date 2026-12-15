"""Factor up to 128 integers below 2^62, fastest.

Portfolio: strip small primes, exact square/cube checks, deterministic
Miller-Rabin (tiered by size), a short Pollard-Brent rho run, then Pollard p-1 (stage B=2000 extended to B=6000, batched
four numbers at a time through a product modulus, using C pow), then
resume rho to completion.  The p-1 exponents are lcm(1..B) as hex
constants.  Duplicate inputs are factored once.
"""
import os
from math import cbrt, gcd, isqrt

# lcm(1..100), lcm(1..500), lcm(1..2000), lcm(1..4000), lcm(1..6000)/lcm(1..2000)
_E100 = 0xcce3c7d6c0f418730ed656fd0b0ed388c0
_E500 = 0xd474c2d4b7330cfeb00f3a1574d81ab823102ec91693c48d9845eb359c0da8609477df49598d1d838c8bb315a5add55bb193f4f790e6ec892e4779986fefd0b8ce5273a38952ee050f1dc5dda487cf80484dd0af21644a26fd100
_E2000 = 0x29cc98f1d1fbce21a00e13ac869ef78b6a4b32f0b371ea76dde82725a850ddd0bbdb685b0958fd0a73c26f1c9831d4f6076216deab73d583ce51fe81211dbede765b6a3d624680e19cb123b58584f190ea85b0e4ea8cc33c11192ff3e2ef726ca135307e6e6fb3b3b44ec3eaea990eb4ba036149aabb72915304d4755161dd21b03198bc05d0b916de7a8c687328f07842fcaaab61af9a1d966b7d0b815d50ca3d560ced8259bb0dfde9c908d005b9dd4e5d9275052296d8c14c753cabbf52769242c2de26043e2c544e72862409c10a26c5f8bf19d93347099741b6bd43677ae51c73f18f509c613d574d168628e8a6ae2e49c797086aec2576833eee8655cd61bad27a55245fa436c63095cab87bf4afabc56c422563953f28f2cfa0e432da15780355bfc5a098ae55bb7d5becb4256005afe4fb4a96293d8e91342a17b34ffa12532ca6356ffde7dd57f6cba0a64d2f8f9752e2c4a5d24cab886f36a1318648054f2cb3ce5400
_E4000 = 0xed266a665497208f0df2a0b99c0afcc56ab4ea7d05e0506afbb058c3072b2b3d33601d1a6f858fac05a3765c5591c6cfcf8927d49d812a045a18040ea5d9e3ca6b2d80efee5f0396b206eaac93f5a8fcd3b288fa8a8bdc85f66d7719904a27b055f7fe846c966b7362b20e5892f35ff909e123b0bbe0ef8f8550abfb795c7d9616e1e74046b7c2fc09be2794f77a9585197b9742ff471acbf5875a4038d295e0eeaff9b997ce74ff27a82c4912dfa9558e6d9df0038a32049d40acfebb369e2f405e1a8b0b992a2fb10dc6a6bb03e840b84b1e33b3cdc91574149ac7e4bcb1e105b3e9961be29ba6b19d0f79d86d7014850f1a2edd5f5a03d22b15a60a5c584f237566aef621be74c5b486d8a2bc6f16c1cfa70f3a51e05514e777ed8474ea8941fefda1e917e37299ae0d23423db772eeb62ce0d4d63835f32da6aa871758313756b02c819a83c3aa2b6c9e37f398a3840936277eb75408747f695199640f083d6067b6df5634558c701b2a7e916ccfbbfb4ae9354234811ed68d20f485c522785536005bdb09e5e32bdd13a9e9e5d661dc349515cf8fa532d334e1943cd2f4acf4d7b4a00cbe389279920b838fce2508a91f452de3345079811c00033369d26f2f77706b79cc17de52630a73ca4c764ad5c90f2c885b438b59f4ad6dd9fb12528b8d26eef95823629e1ce1d5bba60a769a98181eab94fb55bf3c72c05b8b3efeca77e4a77b3f9a22cf77c65be26ce0bac47255f1226b0cb81ff2df18e9dd5084eaa2d4d8dac0f249fccc0aafba0b90009761638b6a4073489f43973417028f9cd8a4809d6187739b24641f323ef09818c22bbfffb41073876dd0dc05e6859c5f388181601c6471d1a850928d8c940ac40f2b36305f0c1e2a5a35228d9bd660831683cc56f9e2e717eeb1ff19c276d7ddedefcdb2da7773a41ce983be22a8a00bc619693b75496a79b2233f6ccac639a63ecd0398c88c810dc65f3c25975bb6a979083c660d80aed79d7abe9c1b800
_RATIO = 0x31cefa642a250162fe0b9fc4de7987702e0af12d738eda32a972874ea9d06fe7beca0a2158b8dce0f20d92c6d502b41cd3fa04d7eda0fae30bfda95d076862d6b3eb45a06dc18dee834ae436503dcc580102a308b411c450e5e86699312c4114891b26db7ce4c49f95f3813462b32fd0b54cafcab2d106ef60214293e4ab16ee06c1885a288016838ede7069fef4983380040406d59c41b8b97aff62035409454213a0cac49c29cb2442465161a88dd29757649e5ea1e3a26f8cc6ae8d70c494b45072e08789c16672f1066608e29af63f5ede88d898dcad878ca55ed7753f84287b8c35d52d4be55230714cf2d85378441077e4f5bad1131f723787d637cebfd8bf4d4da02c08448422eebc9b0d6c3c026994943872ec3dcb05a2e64a6f5f817497c1495e66216c27599344a26d2681a5efc336da6e402f4a0bef959fb66c3ca93466afb3c958b38b9f5cbb50c2b86333c4cd64a809b066dc0e8c6fb5d6b586b649e0a1a5f1149c39ab76687225478452843b7da3413ac943c9e4f5527184c0df8f0f580e2da5604409c87b1d7bd66b9a93c5bcb9254dc2d397b8c3d62d9327e45c0e9e1e2ea83efd36f46ff0ffc63c441049a61f0831064be11e1e81186cb144703e24d60339182bbb2645a244d9b93b6a3033aeb1a9cdcca89ccf3bffbeef94c68ab03696a8074a5616bda69e28a19d2e926ba725ee0594b063ea5873b5dc5a830a6f916dee60226e50374cfab8eec8c1eef34a4fce45085091975e840da8fb4c139dbeff4854881f43e73f86664d7060664102153476ec59ca801fbc1eaa23f5036dcfef47846727505b780892450a702682934edc842a370fb11004aee4b746b3a4fbba11a9986fea12adcfb7ccf448a910388ac83b8c8e0937b4bc7c89850c09ae94b98c75bbe05bde21163f4b174af5ac81d6eaee53f4462ac0d88fdbcb86e692b70a7188b8caeb3ca7cacbf03dcdb410fc8235343fc03b44173ffdfde80893ae674a1d08936ac92b1b8eb59a4


def is_prime(n):
    """Deterministic Miller-Rabin; caller guarantees n > 37^2 and n is
    coprime to every prime <= 37."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho_run(n, st, budget):
    """Pollard-Brent rho, batch gcd every 64 compare steps.

    st is [y, x, r, steps, c, stage, left] and is updated in place so
    a run can be paused at `budget` evaluations and resumed later.
    Stage 0 advances y bare for r steps; stage 1 advances another r
    steps accumulating the product of (x - y).  Returns a proper
    factor of n, or None if the budget ran out first.
    """
    y, x, r, steps, c, stage, left = st
    while steps < budget:
        chunk = left
        room = budget - steps
        if chunk > 64:
            chunk = 64
        if chunk > room:
            chunk = room
        if stage == 0:
            if chunk % 8 == 0:
                for _ in range(chunk // 8):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
            else:
                for _ in range(chunk):
                    y = (y * y + c) % n
            steps += chunk
            left -= chunk
            if left == 0:
                stage = 1
                left = r
            continue
        ys = y
        q = 1
        if chunk % 8 == 0:
            for _ in range(chunk // 8):
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
        else:
            for _ in range(chunk):
                y = (y * y + c) % n
                q = q * (x - y) % n
        steps += chunk
        left -= chunk
        g = gcd(q, n)
        if g > 1:
            if g < n:
                st[0], st[1], st[2], st[3], st[4], st[5], st[6] = \
                    y, x, r, steps, c, stage, left
                return g
            yy = ys
            g = 1
            for _ in range(chunk):
                yy = (yy * yy + c) % n
                g = gcd(x - yy, n)
                if g > 1:
                    break
            if 1 < g < n:
                st[0], st[1], st[2], st[3], st[4], st[5], st[6] = \
                    y, x, r, steps, c, stage, left
                return g
            # y returned to the anchor modulo n itself (a full cycle,
            # possibly a fixed point): this polynomial can never split
            # n, so restart with a new one, keeping the step count.
            c += 2
            y = 2
            x = y
            r = 16
            stage = 0
            left = r
            continue
        if left == 0:
            x = y
            r *= 2
            stage = 0
            left = r
            if steps > 3000000:  # pathological: restart, new polynomial
                c += 2
                y = 2
                x = y
                r = 16
                stage = 0
                left = r
                steps = 0
    st[0], st[1], st[2], st[3], st[4], st[5], st[6] = \
        y, x, r, steps, c, stage, left
    return None

def decompose(idx, n, results, unresolved, skip_p1):
    """Strip small factors / powers / primes off n; queue any hard
    composite remainder as [idx, m, skip_p1, rho_state]."""
    stack = [n]
    out = results[idx]
    while stack:
        m = stack.pop()
        if m % 2 == 0:
            tz = (m & -m).bit_length() - 1
            out.extend([2] * tz)
            m >>= tz
            if m == 1:
                continue
        for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if m % p == 0:
                while m % p == 0:
                    m //= p
                    out.append(p)
                if m == 1:
                    break
        if m == 1:
            continue
        if m < 1369:  # 37^2: no factor <= 37 left, so m is prime
            out.append(m)
            continue
        sroot = isqrt(m)
        if sroot * sroot == m:
            stack.append(sroot)
            stack.append(sroot)
            continue
        r = int(cbrt(m) + 0.5)
        while (r + 1) ** 3 <= m:
            r += 1
        while r ** 3 > m:
            r -= 1
        if r ** 3 == m:
            stack.append(r)
            stack.append(r)
            stack.append(r)
            continue
        if is_prime(m):
            out.append(m)
            continue
        if m > 17592186044416:  # a few Fermat steps: close prime pairs
            a = sroot + 1
            for _ in range(8):
                b2 = a * a - m
                b = isqrt(b2)
                if b * b == b2 and a > b + 1:
                    stack.append(a - b)
                    stack.append(a + b)
                    break
                a += 1
            else:
                unresolved.append([idx, m, skip_p1, None])
        else:
            unresolved.append([idx, m, skip_p1, None])


def separate(n):
    """p-1 gcd came out as n itself: retry with smaller stages."""
    for e in (_E100, _E500, _E2000, _E4000):
        g = gcd(pow(2, e, n) - 1, n)
        if 1 < g < n:
            return g
    return None


def solve(nums):
    uniq = []
    seen = {}
    order = []
    for n in nums:
        uid = seen.get(n)
        if uid is None:
            uid = len(uniq)
            seen[n] = uid
            uniq.append(n)
        order.append(uid)
    results = [[] for _ in uniq]
    unresolved = []
    for uid, n in enumerate(uniq):
        decompose(uid, n, results, unresolved, False)

    while unresolved:
        # Short rho run first: cheap factors never reach p-1.
        survivors = []
        nxt = []
        for item in unresolved:
            idx, m, skip_p1, st = item
            if st is None:
                st = item[3] = [2, 2, 16, 0, 1, 0, 16]
            budget = 1024 if (m > 17592186044416 and not skip_p1) else 1 << 62
            g = rho_run(m, st, budget)
            if g is None:
                survivors.append(item)
            else:
                decompose(idx, g, results, nxt, skip_p1)
                decompose(idx, m // g, results, nxt, skip_p1)
        unresolved = nxt
        if not survivors:
            continue
        # Pollard p-1, batched through a product modulus, in two stages.
        k = len(survivors)
        nchunks = (k + 3) // 4
        base, extra = divmod(k, nchunks)
        pos = 0
        for ci in range(nchunks):
            size = base + (1 if ci < extra else 0)
            chunk = survivors[pos:pos + size]
            pos += size
            prod = 1
            for item in chunk:
                prod *= item[1]
            a = pow(2, _E2000, prod)
            remaining = []
            for item in chunk:
                idx, m = item[0], item[1]
                g = gcd(a - 1, m)
                if g == 1:
                    remaining.append(item)
                elif g < m:
                    decompose(idx, g, results, unresolved, True)
                    decompose(idx, m // g, results, unresolved, True)
                else:
                    g2 = separate(m)
                    if g2 is None:
                        item[2] = True
                        unresolved.append(item)
                    else:
                        decompose(idx, g2, results, unresolved, True)
                        decompose(idx, m // g2, results, unresolved, True)
            if not remaining:
                continue
            prod = 1
            for item in remaining:
                prod *= item[1]
            a = pow(a % prod, _RATIO, prod)
            for item in remaining:
                idx, m = item[0], item[1]
                g = gcd(a - 1, m)
                if g == 1:
                    item[2] = True  # p-1 exhausted: resume rho next round
                    unresolved.append(item)
                elif g < m:
                    decompose(idx, g, results, unresolved, True)
                    decompose(idx, m // g, results, unresolved, True)
                else:
                    g2 = separate(m)
                    if g2 is None:
                        item[2] = True
                        unresolved.append(item)
                    else:
                        decompose(idx, g2, results, unresolved, True)
                        decompose(idx, m // g2, results, unresolved, True)

    lines = []
    for uid in order:
        fac = results[uid]
        fac.sort()
        lines.append(" ".join(map(str, fac)))
    return lines


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read().split()
        count = int(data[0])
        nums = [int(t) for t in data[1:1 + count]]
        text = "\n".join(solve(nums)) + "\n"
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write(text)
    else:  # local fallback: stdin -> stdout
        import sys
        data = sys.stdin.buffer.read().split()
        if data:
            count = int(data[0])
            nums = [int(t) for t in data[1:1 + count]]
            sys.stdout.write("\n".join(solve(nums)) + "\n")


main()
