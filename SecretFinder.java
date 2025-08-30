import java.math.BigInteger;

public class SecretFinder {

    // Convert number string in given base to BigInteger
    static BigInteger convertToDecimal(String value, int base) {
        return new BigInteger(value, base);
    }

    // Solve polynomial using Gaussian elimination with BigInteger
    static BigInteger[] solvePolynomial(BigInteger[] x, BigInteger[] y, int k) {
        BigInteger[][] A = new BigInteger[k][k];
        BigInteger[] b = new BigInteger[k];

        for (int i = 0; i < k; i++) {
            BigInteger xi = x[i];
            b[i] = y[i];
            for (int j = 0; j < k; j++) {
                A[i][j] = xi.pow(k - 1 - j);
            }
        }

        // Gaussian elimination
        for (int i = 0; i < k; i++) {
            // Pivot
            int pivot = i;
            for (int j = i + 1; j < k; j++)
                if (A[j][i].abs().compareTo(A[pivot][i].abs()) > 0) pivot = j;

            BigInteger[] tempRow = A[i]; A[i] = A[pivot]; A[pivot] = tempRow;
            BigInteger tempB = b[i]; b[i] = b[pivot]; b[pivot] = tempB;

            // Eliminate
            for (int j = i + 1; j < k; j++) {
                BigInteger factor = A[j][i].divide(A[i][i]);
                for (int col = i; col < k; col++)
                    A[j][col] = A[j][col].subtract(factor.multiply(A[i][col]));
                b[j] = b[j].subtract(factor.multiply(b[i]));
            }
        }

        // Back substitution
        BigInteger[] coeff = new BigInteger[k];
        for (int i = k - 1; i >= 0; i--) {
            BigInteger sum = b[i];
            for (int j = i + 1; j < k; j++)
                sum = sum.subtract(A[i][j].multiply(coeff[j]));
            coeff[i] = sum.divide(A[i][i]);
        }
        return coeff;
    }

    public static void main(String[] args) {

        // ------------------ Test Case 1 ------------------
        int k1 = 3;
        BigInteger[] x1 = {BigInteger.ONE, BigInteger.valueOf(2), BigInteger.valueOf(3)};
        BigInteger[] y1 = {
            convertToDecimal("4", 10),
            convertToDecimal("111", 2),
            convertToDecimal("12", 10)
        };

        BigInteger[] coeff1 = solvePolynomial(x1, y1, k1);
        System.out.println("Test Case 1 Secret (constant term) = " + coeff1[coeff1.length - 1]);

        // ------------------ Test Case 2 ------------------
        int k2 = 7;
        BigInteger[] x2 = {BigInteger.ONE, BigInteger.valueOf(2), BigInteger.valueOf(3),
                           BigInteger.valueOf(4), BigInteger.valueOf(5), BigInteger.valueOf(6),
                           BigInteger.valueOf(7)};
        BigInteger[] y2 = {
            convertToDecimal("13444211440455345511", 6),
            convertToDecimal("aed7015a346d635", 15),
            convertToDecimal("6aeeb69631c227c", 15),
            convertToDecimal("e1b5e05623d881f", 16),
            convertToDecimal("316034514573652620673", 8),
            convertToDecimal("2122212201122002221120200210011020220200", 3),
            convertToDecimal("20120221122211000100210021102001201112121", 3)
        };

        BigInteger[] coeff2 = solvePolynomial(x2, y2, k2);
        System.out.println("Test Case 2 Secret (constant term) = " + coeff2[coeff2.length - 1]);
    }
}
