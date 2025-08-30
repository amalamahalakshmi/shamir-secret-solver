// ShamirSecretSolver.java
import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.*;
import java.util.regex.*;

public class ShamirSecretSolver {

    // Rational with BigInteger numerator/denominator
    static final class Rational {
        final BigInteger num;
        final BigInteger den;

        Rational(BigInteger n, BigInteger d) {
            if (d.signum() == 0) throw new ArithmeticException("Zero denominator");
            if (d.signum() < 0) { n = n.negate(); d = d.negate(); }
            BigInteger g = n.gcd(d);
            if (!g.equals(BigInteger.ONE)) {
                n = n.divide(g);
                d = d.divide(g);
            }
            this.num = n;
            this.den = d;
        }
        Rational(BigInteger n) { this(n, BigInteger.ONE); }
        static Rational zero() { return new Rational(BigInteger.ZERO); }
        static Rational one() { return new Rational(BigInteger.ONE); }

        Rational add(Rational o) {
            BigInteger nn = this.num.multiply(o.den).add(o.num.multiply(this.den));
            BigInteger dd = this.den.multiply(o.den);
            return new Rational(nn, dd);
        }
        Rational sub(Rational o) {
            BigInteger nn = this.num.multiply(o.den).subtract(o.num.multiply(this.den));
            BigInteger dd = this.den.multiply(o.den);
            return new Rational(nn, dd);
        }
        Rational mul(Rational o) {
            return new Rational(this.num.multiply(o.num), this.den.multiply(o.den));
        }
        Rational div(Rational o) {
            if (o.num.signum() == 0) throw new ArithmeticException("Division by zero Rational");
            return new Rational(this.num.multiply(o.den), this.den.multiply(o.num));
        }
        @Override
        public boolean equals(Object obj) {
            if (!(obj instanceof Rational)) return false;
            Rational r = (Rational) obj;
            return this.num.equals(r.num) && this.den.equals(r.den);
        }
        @Override
        public int hashCode() {
            return Objects.hash(num, den);
        }
        @Override
        public String toString() {
            if (den.equals(BigInteger.ONE)) return num.toString();
            return num.toString() + "/" + den.toString();
        }
        boolean isInteger() { return den.equals(BigInteger.ONE); }
        BigInteger toBigIntegerOrThrow() {
            if (!isInteger()) throw new ArithmeticException("Not integer: " + this.toString());
            return num;
        }
    }

    static final class Share {
        final BigInteger x;
        final Rational y;
        final String raw;

        Share(BigInteger x, Rational y, String raw) {
            this.x = x; this.y = y; this.raw = raw;
        }
        @Override
        public String toString() { return "(" + x + ", " + y + ")"; }
    }

    public static void main(String[] args) throws Exception {
        if (args.length < 1) {
            System.out.println("Usage: java ShamirSecretSolver input.json");
            return;
        }
        String json = readFile(args[0]);
        json = stripCommentsAndWhitespace(json);

        ParseResult pr = parseJsonInput(json);
        int k = pr.k;
        List<Share> shares = pr.points;

        System.out.println("Parsed k = " + k + ", total shares = " + shares.size());
        for (Share s : shares) System.out.println("  " + s);

        Map<Rational, List<int[]>> secretToCombs = new HashMap<>();
        List<int[]> combs = generateCombinationsIndices(shares.size(), k);
        for (int[] comb : combs) {
            List<Share> subset = new ArrayList<>();
            for (int idx : comb) subset.add(shares.get(idx));
            Rational secret = lagrangeSecretAtZero(subset);
            secretToCombs.computeIfAbsent(secret, z -> new ArrayList<>()).add(comb);
        }

        Rational bestSecret = null;
        int bestCount = -1;
        for (Map.Entry<Rational, List<int[]>> e : secretToCombs.entrySet()) {
            int count = e.getValue().size();
            if (count > bestCount) { bestCount = count; bestSecret = e.getKey(); }
        }

        System.out.println("\nMost common secret: " + bestSecret + " (appears in " + bestCount + "/" + combs.size() + " combinations)");

        int[] repComb = secretToCombs.get(bestSecret).get(0);
        List<Share> repPoints = new ArrayList<>();
        for (int idx : repComb) repPoints.add(shares.get(idx));

        List<Rational> poly = polynomialFromPoints(repPoints);

        List<BigInteger> invalidXs = new ArrayList<>();
        for (Share s : shares) {
            Rational val = evaluatePoly(poly, s.x);
            if (!val.equals(s.y)) invalidXs.add(s.x);
        }

        System.out.println("Reconstructed polynomial coefficients (a0 + a1 x + ...):");
        for (int i = 0; i < poly.size(); ++i) System.out.println("  a" + i + " = " + poly.get(i));
        if (bestSecret.isInteger()) {
            System.out.println("Secret (integer) = " + bestSecret.toBigIntegerOrThrow());
        } else {
            System.out.println("Secret (rational) = " + bestSecret);
        }
        if (invalidXs.isEmpty()) {
            System.out.println("All shares are consistent (no invalid share found).");
        } else {
            System.out.println("Invalid share x-values: " + invalidXs);
        }
    }

    static String readFile(String path) throws IOException {
        return new String(Files.readAllBytes(Paths.get(path)));
    }
    static String stripCommentsAndWhitespace(String s) {
        return s.replaceAll("\\r?\\n", "").trim();
    }

    static final class ParseResult { int k; List<Share> points; ParseResult(int k, List<Share> p){ this.k=k; this.points=p; } }

    static ParseResult parseJsonInput(String json) {
        Pattern keysBlock = Pattern.compile("\"keys\"\\s*:\\s*\\{[^}]*\"k\"\\s*:\\s*(\\d+)[^}]*\\}");
        Matcher mKeys = keysBlock.matcher(json);
        if (mKeys.find()) {
            Pattern kPat = Pattern.compile("\"k\"\\s*:\\s*(\\d+)");
            Matcher mk = kPat.matcher(mKeys.group());
            int k = 0;
            if (mk.find()) k = Integer.parseInt(mk.group(1));
            Pattern entry = Pattern.compile("\"(\\d+)\"\\s*:\\s*\\{[^}]*\"base\"\\s*:\\s*\"(\\d+)\"[^}]*\"value\"\\s*:\\s*\"([^\"]*)\"[^}]*\\}");
            Matcher me = entry.matcher(json);
            List<Share> pts = new ArrayList<>();
            while (me.find()) {
                BigInteger x = new BigInteger(me.group(1));
                String baseStr = me.group(2);
                String valueStr = me.group(3);
                Rational y = decodeBaseValue(baseStr, valueStr);
                pts.add(new Share(x, y, baseStr + ":" + valueStr));
            }
            return new ParseResult(k, pts);
        }

        Pattern kSimple = Pattern.compile("\"k\"\\s*:\\s*(\\d+)");
        Matcher mk2 = kSimple.matcher(json);
        int k = 0;
        if (mk2.find()) k = Integer.parseInt(mk2.group(1));
        Pattern pair = Pattern.compile("\\[\\s*\"(\\d+)\"\\s*,\\s*\"([^\"]*)\"\\s*\\]");
        Matcher mp = pair.matcher(json);
        List<Share> pts = new ArrayList<>();
        while (mp.find()) {
            BigInteger x = new BigInteger(mp.group(1));
            String yraw = mp.group(2);
            Rational y = decodeEncodedStringToRational(yraw);
            pts.add(new Share(x, y, yraw));
        }
        return new ParseResult(k, pts);
    }

    static Rational decodeBaseValue(String baseStr, String valStr) {
        int base = Integer.parseInt(baseStr);
        BigInteger acc = BigInteger.ZERO;
        BigInteger bigBase = BigInteger.valueOf(base);
        for (int i = 0; i < valStr.length(); ++i) {
            char c = valStr.charAt(i);
            int digit;
            if (c >= '0' && c <= '9') digit = c - '0';
            else if (c >= 'a' && c <= 'z') digit = 10 + (c - 'a');
            else if (c >= 'A' && c <= 'Z') digit = 10 + (c - 'A');
            else throw new IllegalArgumentException("Invalid char in base-value: " + c);
            if (digit >= base) throw new IllegalArgumentException("Digit " + c + " invalid for base " + base);
            acc = acc.multiply(bigBase).add(BigInteger.valueOf(digit));
        }
        return new Rational(acc);
    }

    static Rational decodeEncodedStringToRational(String s) {
        s = s.trim();
        if (s.matches("0[xX][0-9a-fA-F]+")) {
            return new Rational(new BigInteger(s.substring(2), 16));
        }
        if (s.matches("\\d+")) {
            return new Rational(new BigInteger(s));
        }
        Pattern func = Pattern.compile("^([a-zA-Z]+)\\((.*)\\)$");
        Matcher mf = func.matcher(s);
        if (mf.matches()) {
            String op = mf.group(1).toLowerCase();
            String inside = mf.group(2).trim();
            List<String> args = splitTopLevelArgs(inside);
            if (args.size() != 2) throw new IllegalArgumentException("Expected 2 args in " + s);
            Rational a = decodeEncodedStringToRational(args.get(0));
            Rational b = decodeEncodedStringToRational(args.get(1));
            switch (op) {
                case "add": return a.add(b);
                case "sub": return a.sub(b);
                case "mul": return a.mul(b);
                case "div": return a.div(b);
                case "pow": {
                    if (!b.isInteger()) throw new IllegalArgumentException("Non-integer exponent in pow");
                    int exp = b.toBigIntegerOrThrow().intValue();
                    if (exp < 0) throw new IllegalArgumentException("Negative exponent not supported");
                    Rational res = Rational.one();
                    for (int i = 0; i < exp; ++i) res = res.mul(a);
                    return res;
                }
                case "mod": {
                    if (!a.isInteger() || !b.isInteger()) throw new IllegalArgumentException("mod expects integers");
                    BigInteger am = a.toBigIntegerOrThrow();
                    BigInteger bm = b.toBigIntegerOrThrow();
                    return new Rational(am.mod(bm));
                }
                default:
                    throw new IllegalArgumentException("Unknown op: " + op);
            }
        }
        throw new IllegalArgumentException("Unable to decode string: " + s);
    }

    static List<String> splitTopLevelArgs(String s) {
        List<String> out = new ArrayList<>();
        int depth = 0;
        StringBuilder cur = new StringBuilder();
        for (int i = 0; i < s.length(); ++i) {
            char c = s.charAt(i);
            if (c == ',' && depth == 0) {
                out.add(cur.toString().trim());
                cur.setLength(0);
                continue;
            }
            if (c == '(') depth++;
            if (c == ')') depth--;
            cur.append(c);
        }
        if (cur.length() > 0) out.add(cur.toString().trim());
        return out;
    }

    static Rational lagrangeSecretAtZero(List<Share> pts) {
        int k = pts.size();
        Rational S = Rational.zero();
        for (int j = 0; j < k; ++j) {
            BigInteger numBig = BigInteger.ONE;
            BigInteger denBig = BigInteger.ONE;
            BigInteger xj = pts.get(j).x;
            for (int m = 0; m < k; ++m) {
                if (m == j) continue;
                BigInteger xm = pts.get(m).x;
                numBig = numBig.multiply(xm);
                denBig = denBig.multiply(xm.subtract(xj));
            }
            Rational lj0 = new Rational(numBig, denBig);
            Rational term = pts.get(j).y.mul(lj0);
            S = S.add(term);
        }
        return S;
    }

    static List<Rational> polynomialFromPoints(List<Share> pts) {
        int k = pts.size();
        List<Rational> poly = new ArrayList<>();
        for (int i = 0; i < k; ++i) poly.add(Rational.zero());

        for (int j = 0; j < k; ++j) {
            List<Rational> polyNum = new ArrayList<>();
            polyNum.add(Rational.one());
            for (int m = 0; m < k; ++m) {
                if (m == j) continue;
                BigInteger xm = pts.get(m).x;
                List<Rational> next = new ArrayList<>(Collections.nCopies(polyNum.size() + 1, Rational.zero()));
                for (int a = 0; a < polyNum.size(); ++a) {
                    next.set(a, next.get(a).add(polyNum.get(a).mul(new Rational(xm.negate()))));
                    next.set(a + 1, next.get(a + 1).add(polyNum.get(a)));
                }
                polyNum = next;
            }
            BigInteger denom = BigInteger.ONE;
            BigInteger xj = pts.get(j).x;
            for (int m = 0; m < k; ++m) if (m != j) denom = denom.multiply(xj.subtract(pts.get(m).x));
            Rational scale = new Rational(pts.get(j).y.num, pts.get(j).y.den.multiply(denom));
            for (int idx = 0; idx < polyNum.size(); ++idx) {
                Rational add = polyNum.get(idx).mul(scale);
                poly.set(idx, poly.get(idx).add(add));
            }
        }
        return poly;
    }

    static Rational evaluatePoly(List<Rational> poly, BigInteger x) {
        Rational res = Rational.zero();
        Rational xp = Rational.one();
        Rational rx = new Rational(x);
        for (Rational coeff : poly) {
            res = res.add(coeff.mul(xp));
            xp = xp.mul(rx);
        }
        return res;
    }

    static List<int[]> generateCombinationsIndices(int n, int k) {
        List<int[]> out = new ArrayList<>();
        generateCombsRec(out, new int[k], 0, n, 0);
        return out;
    }
    static void generateCombsRec(List<int[]> out, int[] cur, int pos, int n, int start) {
        if (pos == cur.length) { out.add(cur.clone()); return; }
        for (int i = start; i <= n - (cur.length - pos); ++i) {
            cur[pos] = i;
            generateCombsRec(out, cur, pos + 1, n, i + 1);
        }
    }
}
