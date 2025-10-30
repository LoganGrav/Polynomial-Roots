import java.util.*;
import java.io.*;


public class polRoot {
    private static int degree;
    private static int[] coeffs;
    private static int iterations;
    private static float root;
    private static float delta;
    private static String outcome;


    public static void main(String[] args) {
        int maxIter = 10000;
        int argCount = 0;
        float secondPoint = 0;
        float initialPoint = 0;
        float esp = Float.MIN_VALUE;
        delta = (float)(0.0000001);
        boolean newtFlag = false;
        boolean biFlag = false;
        boolean secFlag = false;
        boolean hybridFlag = false;
        String fileName = null;
        String newFileName = null;
        


        if (args[argCount].equals("-newt")) {           //Newtons Method
            newtFlag = true;
            argCount ++;

            if (args[argCount].equals("-maxIter")) {    //Check for maxIter
                argCount ++;
                maxIter = Integer.parseInt(args[argCount]);
                argCount ++;
            }

            initialPoint = Float.parseFloat(args[argCount]);
            argCount ++;
            fileName = args[argCount];


        } else if (args[argCount].equals("-sec")) {        //Secants method
            secFlag = true;
            argCount ++;

            if (args[argCount].equals("-maxIter")) {
                argCount ++;
                maxIter = Integer.parseInt(args[argCount]);
                argCount ++;
            }

            initialPoint = Float.parseFloat(args[argCount]);
            argCount ++;
            secondPoint = Float.parseFloat(args[argCount]);
            argCount++;
            fileName = args[argCount];


        } else if (args[argCount].equals("-hybrid")) {      //Hybrid method
            hybridFlag = true;
            argCount ++;

            if (args[argCount].equals("-maxIter")) {
                argCount ++;
                maxIter = Integer.parseInt(args[argCount]);
                argCount ++;
            }

            initialPoint = Float.parseFloat(args[argCount]);
            argCount ++;
            secondPoint = Float.parseFloat(args[argCount]);
            argCount ++;
            fileName = args[argCount];


        } else {                                                      //Default bisection method
             biFlag = true;

            if (args[argCount].equals("-maxIter")) {
                argCount ++;
                maxIter = Integer.parseInt(args[argCount]);
                argCount ++;
            }

            initialPoint = Float.parseFloat(args[argCount]);
            argCount ++;
            secondPoint = Float.parseFloat(args[argCount]);
            argCount++;
            fileName = args[argCount];
        }
        
        //Reading input file
        try (BufferedReader reader = new BufferedReader(new FileReader(fileName))) {
            degree = Integer.parseInt(reader.readLine().trim());
            coeffs = new int[degree + 1];
            String[] coeffStrings = reader.readLine().trim().split(" +");
            for (int i = 0; i <= degree; i++) {
                coeffs[i] = Integer.parseInt(coeffStrings[i]);
            }

        }

        catch (Exception e) {
            System.err.println("Error" + e.getMessage());
        }
        newFileName = fileName.replace("pol", "sol");


        //Analyze flags
        if (biFlag == true) {
            bisection(initialPoint, secondPoint, maxIter, esp);
        } else if (secFlag == true) {
            secant(initialPoint, secondPoint, maxIter, esp);
        } else if (newtFlag == true) {
            newton(initialPoint, maxIter, esp);
        } else if (hybridFlag == true) {
            hybrid(initialPoint, secondPoint, maxIter, esp);
        }

        //call output method
        output(root, iterations, outcome, newFileName);
    }


    //output method
    private static void output(float root, int iterations, String outcome, String newFileName) {
        try (BufferedWriter writer = new BufferedWriter(new FileWriter(newFileName))) {
            writer.write(Float.toString(root) + "  " + Integer.toString(iterations) + "  " + outcome);
        }

        catch (Exception e) {
            System.out.println("Output error.");
        }
    }


    // function
    private static float f(float a) {
        float answer = 0;
        for (int i = degree; i >= 0; i--) {
            answer = answer + (float)(coeffs[degree - i]*Math.pow(a, i));
        }
        return answer;
    }

    //derivative of function
    private static float derF(float a) {
        float answer = 0;
        for (int i = degree; i > 0; i--) {
            answer = answer + (float)(i * coeffs[degree - i] * Math.pow(a, i-1));
        }
        return answer;
    }



    //bisection method
    private static void bisection(float a, float b, int maxIter, float eps) {
        float fa = f(a);
        float fb = f(b);
        float c = 0;

        if (fa * fb >= 0) {
            root = (float)(-1.0);
            iterations = 0;
            outcome = "fail";
            return;
        }

        float error = b - a;

        for (iterations = 1; iterations < maxIter; iterations++) {
            error = error / 2;
            c = a + error;
            float fc = f(c);

            if (Math.abs(error) < eps | fc == 0) {
                root = c;
                outcome = "success";
                return;
            }
            if (fa * fc < 0) {
                b = c;
                fb = fc;
            } else {
                a = c;
                fa = fc;
            }
        }

        root = c;
        outcome = "fail";
        return;
    }




    //Secant method
    private static void secant(float a, float b, int maxIter, float eps) {
        float fa = f(a);
        float fb = f(b);
        float temp = 0;
        float d = 0;

        if (Math.abs(fa) > Math.abs(fb)) {
            temp = a;
            a = b;
            b = temp;
            temp = fa;
            fa = fb;
            fb = temp;
        }

        for (iterations = 1; iterations < maxIter; iterations ++) {
            if (Math.abs(fa) > Math.abs(fb)) {
                temp = a;
                a = b;
                b = temp;
                temp = fa;
                fa = fb;
                fb = temp;
            }
            
            d = (b - a) / (fb - fa);
            b = a;
            fb = fa;
            d = d*fa;

            if (Math.abs(d) < eps) {
                root = a;
                outcome = "success";
                return;
            }

            a = a-d;
            fa = f(a);
        }

        root = a;
        outcome = "fail";
        return;
    }


    //newtons method
    private static void newton(float x, int maxIter, float eps) {
        float fx = f(x);

        for (iterations = 1; iterations < maxIter; iterations++) {
            float fd = derF(x);
            if (Math.abs(fd) < delta) {
                root = x;
                outcome = "fail";
                return;
            }

            float d = fx/fd;
            x = x-d;
            fx = f(x);

            if (Math.abs(d) < eps) {
                root = x;
                outcome = "success";
                return;
            }
        }

        root = x;
        outcome = "fail";
        return;
    }



    /*hybrid of newtons method and bisection, according to the iternet I should
    only use newton's method if c = (a+b)/2. and a < c-(f(c)/f'(c)) < b, and I should
    otherwise use bisection, so thats what i did. */
    private static void hybrid(float a, float b, int maxIter, float eps) {
        float x = 0;
        for (iterations = 1; iterations < maxIter; iterations++) {
            float c = (a + b)/2;
            float fc = f(c);
            float derFc = derF(c);
            float d = c - (fc/derFc);
            if (a < (c - d) && (c - d) < b) {
                x = d;
            } else {
                x = c;
            }
            float fx = f(x);
            if (Math.abs(fx) < eps) {
                root = x;
                outcome = "success";
                return;
            }
            float fa = f(a);
            if (fa * fx < 0) {
                b = x;
            } else {
                a = x;
            }
        }

        root = x;
        outcome = "fail";
        return;
    }

}
