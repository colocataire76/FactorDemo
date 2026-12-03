#include <cmath>
#include <cstdlib>
#include <ctime>
#include <exception>
#include <functional>
#include <gmp.h>
#include <iostream>
#include <string>
#include <vector>
#include <sstream>
#include <gmpxx.h>
#include <chrono>


mpz_class modexp(mpz_class b, mpz_class e, mpz_class m){
    mpz_class res = 1;
    b %= m;
    while (e > 0){
        if (e % 2 == 1) res = (res * b) % m;
        e = e >> 1;
        b = (b * b) % m;
    }
    return res;
}


// gcd for mpz_class
mpz_class gcd(mpz_class a, mpz_class b){
    mpz_class res;
    mpz_gcd(res.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
    return res;
}

/** Probabilistic primality test, better than Fermat's Difference of Squares */
bool miller_rabin(mpz_class n){
    if (n <= 1) return false;
    if (n <= 3) return true;
    if (n % 2 == 0) return false;
    mpz_class d = n - 1;
    int s = 0;
    while (d % 2 == 0){
        d /= 2;
        s++;
    }
    mpz_class threshold("3825123056546413051");
    // n < 3,317,044,064,279,371 
    std::vector<mpz_class> bases;
    
    if (n < threshold){
        // n < 3,317,044,064,279,371 
        // these bases are good according to Jim Sinclair
        bases = {2, 3, 5, 7, 11, 13, 17, 19, 23};
        for(mpz_class a_val : bases){
            if (n <= a_val) break;

            mpz_class a = a_val;
            mpz_class x = modexp(a, d, n);

            if(x == 1 || x == n - 1) continue;
            bool composite = true;
            for (int r = 1; r < s; r++){
                x = (x * x) % n;
                if (x == n - 1){
                    composite = false;
                    break;
                }
            }
            if (composite) return false;
        }
        return true;
    } else {
        gmp_randclass rng(gmp_randinit_default);
        
        rng.seed(std::chrono::high_resolution_clock::now().time_since_epoch().count());
        for(int i = 0; i < 25; i++){
            mpz_class a = rng.get_z_range((mpz_class)(n - 1)) + 2;
            if (a < 2 || a > n - 2) a = 2;
            bool composite = true;
            mpz_class x = modexp(a, d, n);

            if(x == 1 || x == n - 1) continue;
            for (int r = 1; r < s; r++){
                x = (x * x) % n;
                if (x == n - 1){
                    composite = false;
                    break;
                }
            }
            if (composite) return false;
        }
        return true;
    }
    
    return  true;
}


//https://www.cs.purdue.edu/homes/ssw/chapter3.pdf
/**
 * This is a naive approach and a method of decomposting a number n that's hundreds of years old.
 * returns 0 if composite and 1 if prime.
 */
int trial(mpz_class n){
    if (n <= 1) return 0;
    if (n == 2) return 1;
    if (n % 2 == 0) return 0;
    mpz_class k;
    mpz_sqrt(k.get_mpz_t(), n.get_mpz_t());
    std::cout << "Checking divisors up to √" << n << " ≈ " << k << "\n";
    mpz_class i = 3;
    unsigned long att = 0;

    while(i <= k){
        att++;
        if (att % 100000 == 0) {  
            std::cout << "Tried " << att << " divisors so far...\n";
        }
        // if a number between 2 and sqrt(n) is a factor of n, n is composite
        if (n % i == 0)
            {
                std::cout << "Found factor: " << i << " × " << (n/i) << "\n";
                return 0;
            }
        i += 2;
    }
    if (!miller_rabin(n)){
        std::cout << "WARNING: " << n << " is a pseudoprime!\nMiller-Rabin detected it as composite.\n";
    }
    // otherwise, n is a prime!
    return 1;
}

/** advanced trial division algorithm that skips composite numbers */
int wheel(mpz_class n){
    if (n <= 1) return 0;
    if (n == 2 || n == 3 || n == 5) return 1;
    if (n % 2 == 0 || n % 3 == 0 || n % 5 == 0) return 0;

    mpz_class k;
    mpz_sqrt(k.get_mpz_t(), n.get_mpz_t());

    std::cout << "Using Mod 30 wheel (skips multiples of 2, 3, 5)\n";
    std::cout << "Checking divisors up to √" << n << " ≈ " << k << "\n";

    //wheel is based on gaps
    int gaps[] = {4, 2, 4, 2, 4, 6, 2, 6};
    mpz_class i = 7;
    int gap_index = 0;
    unsigned long checked = 0;

    while (i <= k){
        checked++;
        if (checked % 100000 == 0) {
            std::cout << "Checked " << checked << " candidates so far...\n";
        }
        if (n % i == 0){
            std::cout << "Found factor: " << i << " × " << (n/i) << "\n";
            return 0;
        }

        i += gaps[gap_index];

        gap_index++;
        if (gap_index == 8) gap_index =  0;
    }
    std::cout << "No factors found after checking " << checked << " candidates.\n";
    return 1;
}

/* For an odd number, Fermat's Difference of Squares method can be used to express n as,
   well, a difference of squares x^2 - y^2.*/
void fermat_difsquare(mpz_class n){
    if (n % 2 == 0 || n <= 1){
        std::cout << "Odd numbers only.\n";
        return;
    }

    mpz_class x;
    mpz_sqrt(x.get_mpz_t(), n.get_mpz_t());
    std::cout << "Starting with x = [√" << n << "] = " << x << "\n";
    if (x * x == n) {
        std::cout << "Perfect square! " << n << " = " << x << "^2\n";
        std::cout << "Factors of " << n << ": " << x << " and " << x << ".\n";
        return;
    }

    if (x * x < n) x++;

    mpz_class t = 2 * x + 1;
    mpz_class r = x * x - n;
    std::cout << "x = " << x << ", r = x^2 - n = " << r << "\n";

    const unsigned long MAX_ITERATIONS = 100000000; 
    unsigned long iterations = 0;

    mpz_class y;
    bool found = false;
    unsigned long checks = 0;
    while(iterations < MAX_ITERATIONS){
        checks++;
        mpz_sqrt(y.get_mpz_t(), r.get_mpz_t());
        if (y * y == r){
            found = true;
            std::cout << "Found perfect square! r = " << r << " = " << y << "^2\n";
            break;
        }
        x++;
        r += t;
        t += 2;
        iterations++;
    }

    if (found) {
        mpz_class f1 = x - y;
        mpz_class f2 = x + y;
        std::cout << "Checks: " << checks << ".\n";
        if (f1 == 1){
            if (!miller_rabin(n)){
                std::cout << "WARNING: " << n << " is a pseudoprime!\n";
            } else {
                std::cout << n << " is probably prime!\n";
            }
        }
        else{
            std::cout << "Found: " << n << " = " << x << "^2 - " << y << "^2 = (" << x << "-" << y << ")×(" << x << "+" << y << ")\n";
            std::cout << "Factors of " << n << ": " << f1 << " and " << f2 << ".\n";
            mpz_class abs;
            std::cout << "Distance: " << y * 2 << ".\n";
        }
    } else {
        std::cout << "Stopped after " << iterations<< " iterations. Factors might be too far from each other.\n";
    }
}

/** The sieve of eratosthenes can generate primes! 
     https://www.geeksforgeeks.org/dsa/sieve-of-eratosthenes/
    */
std::vector<unsigned long> sieve(unsigned long n){
    if (n < 2) return {};
    // boolean array
    std::vector<bool> prime(n + 1, true);
    prime[0] = prime[1] = false;
    for (unsigned long p = 2; p * p <= n; p++) {
        if (prime[p] == true) {
            
            // mark as false
            for (unsigned long i = p * p; i <= n; i += p)
                prime[i] = false;
        }
    }

    std::vector<unsigned long> res;
    for (unsigned long p = 2; p <= n; p++){
        if (prime[p]){ 
            res.push_back(p);
        }
    }

    return res;
}


double timer(std::function<void()> func){
    auto start = std::chrono::high_resolution_clock::now();
    func();
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double, std::milli> elapsed = end - start;
    return elapsed.count();
}

/** Pollard’s p − 1 method
chooses a large integer L with many divisors of the form p − 1 to try many po-
tential prime factors p of n at once.*/
void pminus1(mpz_class n, mpz_class bound){
    if (n <= 1) {
        std::cout << "Input must be greater than 1.\n";
        return;
    }
    
    unsigned long bval = bound.get_ui();
    if (bval < 2){
        std::cout << "Bound must be at least 2.\n";
        return;
    }

    std::cout << "Computing E = product of prime^k <= " << bound << "\n";
    std::vector<unsigned long> primes = sieve(bval);
    std::cout << "Found " << primes.size() << " primes up to " << bval << "\n";
    
    
    for (mpz_class b = 2; b < 10; b++){
        mpz_class exp = 1;
        std::cout << "Trying base " << b << ".\n";
        mpz_class base = b;
        for (unsigned long prime : primes){
            mpz_class pm(prime);
            mpz_class pp = pm;
            int power = 0;
            while (pp <= bound){
                exp *= pm;
                pp *= pm;
                power++;
            }
            
            if (power > 0) {
                std::cout << "  Prime " << prime << "^" << power << " contributes to exponent E = " << exp << "\n";
                mpz_class basemod = modexp(base, exp, n);
                mpz_class result = gcd(basemod - 1, n);

                std::cout << "Result: " << base << "^E ≡ " << basemod << " (mod " << n << ")\n";
                std::cout << "Computing GCD(" << basemod << " - 1, " << n << ") = " << result << "\n";

                if (result == 1){
                    std::cout << "GCD is 1.\n";
                    if (miller_rabin(n)) std::cout << "WARNING: " << n << " is actually prime!\n";

                } else if (result == n) {
                    std::cout << "GCD is " << n << ".\n";
                    if (miller_rabin(n)) std::cout << "WARNING: " << n << " is actually prime!\n";
                } else {
                    mpz_class f1 = result;
                    mpz_class f2 = n / result;
                    std::cout << "Found non-trivial factor.\n";
                    mpz_class p, q;
                    p = (f1 < f2) ? f1 : f2;
                    q = (f1 < f2) ? f2 : f1;
                    std::cout << "Factors: " << p << " and " << q << "\n";
                    std::cout << "p - 1 is " << (p - 1) << ", smooth over bound " << bound << ".\n";
                    if (!miller_rabin(result)) std::cout << "Note: " << result << " is composite.\n";
                    if (!miller_rabin(n/result)) std::cout << "Note: " << (n/result) << " is composite.\n";
                    return;
                }
            }
        }
    }

    std::cout << "All bases failed, try another bound.\n";
}

void rho(mpz_class n){
    if (n % 2 == 0){
        std::cout << "Factor is 2.\n";
        return;
    }

    std::cout << "Using f(x) = (x^2 + c) mod " << n << "\n";

    mpz_class c = 1;
    mpz_class x, y, d;
    int i = 0;
    for (i = 0; i < 10; i++){    
        x = 2; y = 2; d = 1;
        std::cout << "\nAttempt " << (i+1) << " with c = " << c << ":\n";
        std::cout << "  Starting: x = 2, y = 2\n";
        unsigned long step = 0;
        while (d == 1){
            x = (x * x + c) % n;
            y = (((y * y + c) % n) * ((y * y + c) % n) + c) % n;
            mpz_class abs_d;
            mpz_class diff = (x > y) ? (x - y) : (y - x);
            mpz_abs(abs_d.get_mpz_t(), diff.get_mpz_t());
            d = gcd(abs_d, n);
            step++;
            if (step % 10000 == 0) {
                std::cout << "  Step " << step << ": x = " << x << ", y = " << y << ", d = " << d << "\n";
            }
        }
        std::cout << "  Took " << step << " steps to find: d = " << d << "\n";
        if (d < n && d > 1) {
            std::cout << "Factors found: " << d << " and " << (n/d) << "!\n";
            if (miller_rabin(d)) std::cout << "  " << d << " is prime.\n";
            else std::cout << "  " << d << " is composite.\n";
            if (miller_rabin(n/d)) std::cout << "  " << (n/d) << " is prime.\n";
            else std::cout << "  " << (n/d) << " is composite.\n";
            return;
        }
        if (d == n) {
            std::cout << "  c value not working (d = n). Trying next c...\n";
        }
        c++;
    }
    if (c == 10) std::cout << "Failed after 10 attempts";
}

void sieve_factor(unsigned long n){
    if (n <= 1){
        std::cout << "Input must be greater than 1.\n";
        return;
    }
    
    unsigned long limit = std::sqrt(n) + 1;
    std::cout << "Sieving primes up to √" << n << " ≈ " << limit << "\n";
    std::vector<unsigned long> primes = sieve(limit);
    std::cout << "Generated " << primes.size() << " primes for testing.\n";

    mpz_class temp(n);
    std::cout << "Testing divisibility of " << n << "...\n";

    std::vector<unsigned long> factors;

    for (unsigned long prime : primes){
        mpz_class p_m(prime);
        int count = 0;
        while (temp % p_m == 0){
            factors.push_back(prime);
            temp /= p_m;
            count++;
        }
        std::cout << " (appears " << count << " time" << (count > 1 || count == 0 ? "s" : "") << ")" << "\n";
        std::cout << "  Remaining: " << temp << "\n";
        if (temp == 1) {
            std::cout << "  All factors found!\n";
            break;
        };
        if (p_m * p_m > temp) {
            std::cout << "  Remaining " << temp << " is prime (no factors ≤ √" << temp << ")\n";
            break;
        }
    }

    if (temp > 1) {
        std::cout << "  Final prime factor: " << temp << "\n";
        factors.push_back(temp.get_si());
    }
    std::cout << "\nComplete factorization of " << n << ":\n";
    std::cout << "  " << n << " = ";
    for (size_t i = 0; i < factors.size(); i++){
        std::cout << factors[i];
        if (i < factors.size() - 1) std::cout << " × ";
    }
    std::cout << "\n";
}

std::vector<std::string> split(const std::string& str, char delimiter) {
    std::vector<std::string> tokens;
    std::stringstream ss(str);
    std::string token;
    while (std::getline(ss, token, delimiter)) {
        tokens.push_back(token);
    }
    return tokens;
}

int main(){
    std::cout << "Integer Factorization Problem Demo\n\n";
    std::cout << "Choose a method (0 to quit):\n";
    std::cout << "1) Trial Division\n";
    std::cout << "2) Wheel Factorization\n";
    std::cout << "3) Fermat's Difference of Squares\n";
    std::cout << "4) Pollard's p - 1\n";
    std::cout << "5) Sieve of Eratosthenes\n";
    std::cout << "6) Pollard's Rho\n";
    std::cout << "7) Miller-Rabin Primality Test\n\n> ";
    int choice;
    std::cin >> choice;
    while (choice < 0 || choice > 7){
        std::cerr << "Invalid choice!\n> ";
        std::cin >> choice;
    }
    switch (choice){
        case 1: {
            std::cout << "Trial division is the oldest method of finding primes.\n";
            std::cout << "Input a number greater than 1. (0 to quit)\n> ";
            std::string input;
            while (std::cin >> input){
                mpz_class n(input);
                if (n.get_ui() == 0) break;
                if (n.get_ui() <= 1) {
                    std::cout << "Input a number greater than 1. (0 to quit)\n> ";
                    continue;
                }
                auto start = std::chrono::high_resolution_clock::now();
                int result = trial(n);
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::milli> elapsed = end - start;
                if (result) std::cout << input << " is prime!\n";
                else std::cout << input << " is composite!\n";
                std::cout << "Time: " << elapsed.count() << " ms\n> ";
                std::cin.clear();
            }
            std::cout << "kthxbye\n";
            break;
        }
        case 2: {  
            std::cout << "Wheel Factorization skips obvious composites (multiples of 2, 3, 5).\n";
            std::cout << "Uses a gap pattern to check ~27%% of numbers instead of 50%%.\n";
            std::cout << "It is an advanced form of trial division, and as such is used for detecting primes.\n";
            std::cout << "Input a number greater than 1. (0 to quit)\n> ";
            std::string input;
            while (std::cin >> input){
                mpz_class n(input);
                if (n.get_ui() == 0) break;
                if (n.get_ui() <= 1) {
                    std::cout << "Input a number greater than 1. (0 to quit)\n> ";
                    continue;
                }
                auto start = std::chrono::high_resolution_clock::now();
                int result = wheel(n);
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::milli> elapsed = end - start;
                if (result) std::cout << input << " is prime!\n";
                else std::cout << input << " is composite!\n";
                std::cout << "Time: " << elapsed.count() << " ms\n> ";
                std::cin.clear();
            }
            std::cout << "kthxbye\n";
            break;
        }
        case 3: {
            std::cout << "Fermat's Difference of Squares is used to find the factors of\n";
            std::cout << "an odd number n, expressed as a square minus a square.\n";
            std::cout << "Essentially, n = a^(2 - b^2 = (a+b)(a-b)), where (a+b) and (a-b) are the factors.\n";
            std::cout << "Input a number greater than 1. (0 to quit)\n> ";
            std::string input;
            while (std::cin >> input){
                mpz_class n(input);
                if (n.get_ui() == 0) break;
                if (n.get_ui() <= 1){
                    std::cout << "Input a number greater than 1. (0 to quit)\n> ";
                    continue;
                }
                auto start = std::chrono::high_resolution_clock::now();
                fermat_difsquare(n);
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::milli> elapsed = end - start;
                std::cout << "Time: " << elapsed.count() << " ms\n> ";
            }
            std::cout << "kthxbye\n";
            break;
        }
        case 4: {
            std::cout << "Pollard's p - 1:\n";
            std::cout << "If p-1 is made of small primes, there can be factors.\n";
            std::cout << "Input a number and bound, both greater than 1 and separated by comma like 1005,5. (0,0 to quit)\n";
            std::string toload;
            while (true){
                std::cin.clear();
                std::getline(std::cin, toload);
                if (toload.empty()){
                    std::cout << "> ";
                    continue;
                }
                std::vector<std::string> parts = split(toload, ',');
                if (parts.size() != 2){
                    std::cout << "Input a number and bound, both greater than 1 and separated by comma like 1005,5. (0,0 to quit)\n> ";
                    continue;
                } 
                try {
                    mpz_class input(parts[0]);
                    mpz_class bound(parts[1]);

                    if (input.get_ui() == 0 && bound.get_ui() == 0) break;
                    if (input.get_ui() <= 1 || bound.get_ui() <= 1){
                        std::cout << "Input a number and bound, both greater than 1 and separated by comma like 1005,5. (0,0 to quit)\n> ";
                        continue;
                    }

                    auto start = std::chrono::high_resolution_clock::now();
                pminus1(input, bound);
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::milli> elapsed = end - start;
                std::cout << "Time: " << elapsed.count() << " ms\n> ";
                } catch (const std::exception& e){
                    std::cerr << "Something went wrong: " << e.what();
                    continue;
                }
            }
            std::cout << "kthxbye\n";
            break;
        }
        case 5: {
            std::cout << "The sieve of eratosthenes, while not in itself an integer factorization algorithm,\n";
            std::cout << "can generate many primes that could be used to divide a number by its primes.\n";
            std::cout << "Input a number greater than 1. (0 to quit)\n> ";
            unsigned long input;
            while (std::cin >> input && input > 0){
                auto start = std::chrono::high_resolution_clock::now();
                sieve_factor(input);
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::milli> elapsed = end - start;
                std::cout << "Time: " << elapsed.count() << " ms\n> ";
            }
            std::cout << "kthxbye\n";
            break;
        }
        case 6: {
            std::cout << "Pollard's Rho doesn't need no stinkin' p - 1 smoothness.\n";
            std::cout << "It instead uses the birthday paradox to find collisions modulo p.\n";
            std::cout << "Input a number greater than 1 (0 to leave)\n> ";
            std::string in;
            while (std::cin >> in){
                mpz_class n(in);
                if (n.get_ui() == 0) break;
                if (n.get_ui() <= 1){
                    std::cout << "Input a number greater than 1. (0 to quit)\n> ";
                    continue;
                }
                auto start = std::chrono::high_resolution_clock::now();
                rho(n);
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::milli> elapsed = end - start;
                std::cout << "Time: " << elapsed.count() << " ms\n> ";
            }
            std::cout << "kthxbye\n";
            break;
        }
        case 7:{
            std::cout << "Miller-Rabin Primality Test\n";
            std::cout << "THE industry standard for detecting primes.\n";
            std::cout << "Normally used in this program for pseudoprime detection.\n";
            std::cout << "Input a number greater than 1. (0 to leave)\n> ";
            std::string in;
            while (std::cin >> in){
                mpz_class n(in);
                if (n.get_ui() == 0) break;
                if (n.get_ui() <= 1){
                    std::cout << "Input a number greater than 1. (0 to quit)\n> ";
                    continue;
                }
                auto start = std::chrono::high_resolution_clock::now();
                if (miller_rabin(n)){
                    std::cout << n << " is prime!\n";
                } else {
                    std::cout << n << " is composite!\n";
                }
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::milli> elapsed = end - start;
                std::cout << "Time: " << elapsed.count() << " ms\n> ";
            }
            std::cout << "kthxbye\n";
            break;
        }
        default: break;
    }
    return 0;
}
