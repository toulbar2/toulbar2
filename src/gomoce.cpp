/*
 * **************** GO\_MOCE Max-2SAT heuristic *******************
 *
 * Copyright (C) 2026 INRAE @ ToulBar2 team
 *
 * Implementation of:
 *     Berend, D., Golan, S., Twitto, Y.
 *     A novel algorithm for max sat calling moce to order.
 *     In Proc. of International Conference on Combinatorial Optimization and Applications.
 *     pp. 302–317.
 *
 */

#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <vector>
#include <queue>
#include <cmath>
#include <chrono>
#include <string>
#include <algorithm>
#include <numeric>

using namespace std;

/* --------------------------------------------------------------------
// Timer management functions
// -------------------------------------------------------------------- */

#include <signal.h>
#include <unistd.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <sys/times.h>

static bool is_interrupted = false;

void timeOut(int sig)
{
    is_interrupted = true;
}

static struct itimerval thetimer = { { 0, 0 }, { 0, 0 } };

/* set a timer (in seconds) */
void timer(int t)
{
    is_interrupted = false;
    if (t <= 0) return;
    signal(SIGVTALRM, timeOut);
    thetimer.it_interval.tv_sec = 0;
    thetimer.it_interval.tv_usec = 0;
    thetimer.it_value.tv_sec = t;
    thetimer.it_value.tv_usec = 0;
    setitimer(ITIMER_VIRTUAL, &thetimer, NULL);
}

// =====================================================================
// DATA STRUCTURES
// =====================================================================

struct Clause {
    long long int weight;
    long long int l1, l2; // l2 == 0 if unit clause
    bool satisfied = false;
};

struct VarCandidate {
    long long int gain;
    long long int var;
    bool operator<(const VarCandidate& other) const {
        return gain < other.gain;
    }
};

// =====================================================================
// HEURISTIC FUNCTIONS
// =====================================================================

class GOMoceMax2SAT {
public:
    long long int num_vars = 0;
    vector<Clause> clauses;
private:
    
    vector<vector<long long int>> pos_occ;
    vector<vector<long long int>> neg_occ;
    
    vector<long long int> score_pos;
    vector<long long int> score_neg;
    
    // Variable domain : 0 = free, 1 = true, -1 = false
    vector<int8_t> assignment;
    priority_queue<VarCandidate> pq;

    void resize_structures(long long int max_v) {
        if (max_v > num_vars) {
            num_vars = max_v;
            pos_occ.resize(num_vars + 1);
            neg_occ.resize(num_vars + 1);
            score_pos.resize(num_vars + 1, 0);
            score_neg.resize(num_vars + 1, 0);
            assignment.resize(num_vars + 1, 0);
        }
    }

    inline void add_lit_score(long long int lit, long long int delta) {
        long long int v = abs(lit);
        if (assignment[v] != 0) return;
        if (lit > 0) score_pos[v] += delta;
        else         score_neg[v] += delta;
        
        pq.push({abs(score_pos[v] - score_neg[v]), v});
    }

public:
    // Reader for wcnf format
    bool load_wcnf(const string& filename) {
        ifstream file(filename);
        if (!file.is_open()) return false;

        string line;
        long long top_weight = -1;

        while (getline(file, line)) {
            if (line.empty() || line[0] == 'c') continue;

            stringstream ss(line);
            if (line[0] == 'p') {
                string p, fmt;
                long long int nv, nc;
                ss >> p >> fmt >> nv >> nc >> top_weight;
                resize_structures(nv);
                clauses.reserve(nc);
                continue;
            }

            string w_str;
            ss >> w_str;
            long long int w = 0;
            if (w_str == "h") {
                w = 1e12; // Hard clauses
            } else {
                w = stoll(w_str);
                if (top_weight != -1 && w >= top_weight) {
                    w = 1e12;
                }
            }

            vector<long long int> lits;
            long long int lit;
            while (ss >> lit && lit != 0) {
                lits.push_back(lit);
                resize_structures(abs(lit));
            }

            if (lits.empty()) continue;

            if (lits.size() == 2 && lits[0] == -lits[1]) {
                continue;
            }
            if (lits.size() == 2 && lits[0] == lits[1]) {
                lits.pop_back();
            }

            Clause c;
            c.weight = w;
            c.l1 = lits[0];
            c.l2 = (lits.size() > 1) ? lits[1] : 0;
            
            long long int c_idx = clauses.size();
            clauses.push_back(c);

            // Factor 2 for unit clauses (2^-1 vs 2^-2)
            long long int factor = (c.l2 == 0) ? 2 : 1;

            for (long long int l : lits) {
                long long int v = abs(l);
                if (l > 0) {
                    pos_occ[v].push_back(c_idx);
                    score_pos[v] += w * factor;
                } else {
                    neg_occ[v].push_back(c_idx);
                    score_neg[v] += w * factor;
                }
            }
        }

        for (long long int v = 1; v <= num_vars; ++v) {
            pq.push({abs(score_pos[v] - score_neg[v]), v});
        }
        return true;
    }

    // GO-MOCE algorithm
    long long int solve() {
        long long int assigned_count = 0;

        while (assigned_count < num_vars) {
            if (is_interrupted) break;

            long long int v = -1;

            // lazy get best free variable
            while (!pq.empty()) {
                VarCandidate top = pq.top();
                pq.pop();
                if (assignment[top.var] == 0 && 
                    top.gain == abs(score_pos[top.var] - score_neg[top.var])) {
                    v = top.var;
                    break;
                }
            }

            if (v == -1) {
                for (long long int i = 1; i <= num_vars; ++i) {
                    if (assignment[i] == 0) { v = i; break; }
                }
            }

            bool val = (score_pos[v] >= score_neg[v]);
            assignment[v] = val ? 1 : -1;
            assigned_count++;

            const auto& sat_clauses   = val ? pos_occ[v] : neg_occ[v];
            const auto& shrunk_clauses = val ? neg_occ[v] : pos_occ[v];

            for (long long int c_idx : sat_clauses) {
                Clause& c = clauses[c_idx];
                if (c.satisfied) continue;
                c.satisfied = true;

                if (c.l2 != 0) {
                    long long int other_lit = (abs(c.l1) == v) ? c.l2 : c.l1;
                    add_lit_score(other_lit, -c.weight);
                }
            }

            for (long long int c_idx : shrunk_clauses) {
                Clause& c = clauses[c_idx];
                if (c.satisfied) continue;

                if (c.l2 != 0) {
                    long long int other_lit = (abs(c.l1) == v) ? c.l2 : c.l1;
                    add_lit_score(other_lit, +c.weight);
                }
            }
        }

        long long int unsat_weight = 0;
        for (const auto& c : clauses) {
            bool l1_true = (c.l1 > 0 && assignment[c.l1] == 1) || (c.l1 < 0 && assignment[-c.l1] == -1);
            bool l2_true = (c.l2 != 0) && ((c.l2 > 0 && assignment[c.l2] == 1) || (c.l2 < 0 && assignment[-c.l2] == -1));
            
            if (!l1_true && !l2_true) {
                unsat_weight += c.weight;
            }
        }

        return unsat_weight;
    }

    void print_solution() const {
        cout << "v";
        for (long long int v = 1; v <= num_vars; ++v) {
            cout << " " << (assignment[v] == 1 ? 1 : 0);
        }
        cout << endl;
    }
};

// =====================================================================
// MAIN ENTRY
// =====================================================================

int main(int argc, char* argv[]) {
    if (argc < 2) {
        cerr << "Usage: " << argv[0] << " <instance.wcnf> [<CPU-time limit in seconds>]" << endl;
        return 1;
    }

    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    GOMoceMax2SAT solver;
    if (!solver.load_wcnf(argv[1])) {
        cerr << "Error reading file." << endl;
        return 1;
    }

    if (argc > 2) {
        timer(atoi(argv[2])); // optional second argument is CPU time limit in seconds for the local search (including problem reformulation but not problem read)
    }

    auto t1 = chrono::high_resolution_clock::now();

    long long int unsat = solver.solve();

    auto t2 = chrono::high_resolution_clock::now();
    double heur_time = chrono::duration<double>(t2 - t1).count();
    cout << "c " << fixed << setprecision(4) << heur_time << " seconds " << solver.num_vars << " vars " << solver.clauses.size() << " clauses" << endl;
    cout << "o " << unsat << "\n";
    solver.print_solution();

    return 0;
}

