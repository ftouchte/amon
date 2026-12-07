// set_operations.cpp
// Lit deux fichiers de nombres (séparés par des espaces / retours à la ligne)
// et calcule : union, intersection, différences A-B et B-A, différence symétrique,
// ainsi que le test d'inclusion.
//
// Compilation : g++ -std=c++17 -O2 -Wall -Wextra -o set_operations set_operations.cpp
// Utilisation : ./set_operations fichier1.txt fichier2.txt [sortie.txt]

#include <algorithm>
#include <fstream>
#include <iostream>
#include <iterator>
#include <set>
#include <string>

using IntSet = std::set<long long>;

// Lit tous les entiers d'un fichier dans un std::set (les doublons sont éliminés).
static bool readSet(const std::string& path, IntSet& out)
{
    std::ifstream file(path);
    if (!file) {
        std::cerr << "Erreur : impossible d'ouvrir '" << path << "'\n";
        return false;
    }

    long long value;
    while (file >> value)
        out.insert(value);

    // Si on s'arrête avant la fin du fichier, c'est qu'un token n'est pas un nombre.
    if (!file.eof()) {
        std::cerr << "Erreur : contenu non numérique dans '" << path << "'\n";
        return false;
    }
    return true;
}

static void print(std::ostream& os, const std::string& label, const IntSet& s)
{
    os << label << " (" << s.size() << " éléments) :\n";
    for (auto it = s.begin(); it != s.end(); ++it)
        os << (it == s.begin() ? "" : " ") << *it;
    os << "\n\n";
}

int main(int argc, char* argv[])
{
    if (argc < 3) {
        std::cerr << "Usage : " << argv[0] << " fichier1.txt fichier2.txt [sortie.txt]\n";
        return 1;
    }

    IntSet a, b;
    if (!readSet(argv[1], a) || !readSet(argv[2], b))
        return 1;

    IntSet uni, inter, diffAB, diffBA, sym;

    std::set_union(a.begin(), a.end(), b.begin(), b.end(),
                   std::inserter(uni, uni.begin()));
    std::set_intersection(a.begin(), a.end(), b.begin(), b.end(),
                          std::inserter(inter, inter.begin()));
    std::set_difference(a.begin(), a.end(), b.begin(), b.end(),
                        std::inserter(diffAB, diffAB.begin()));
    std::set_difference(b.begin(), b.end(), a.begin(), a.end(),
                        std::inserter(diffBA, diffBA.begin()));
    std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(),
                                  std::inserter(sym, sym.begin()));

    const bool aInB = std::includes(b.begin(), b.end(), a.begin(), a.end());
    const bool bInA = std::includes(a.begin(), a.end(), b.begin(), b.end());

    // Affichage console
    print(std::cout, "A", a);
    print(std::cout, "B", b);
    print(std::cout, "Union (A ∪ B)", uni);
    print(std::cout, "Intersection (A ∩ B)", inter);
    print(std::cout, "Différence (A \\ B)", diffAB);
    print(std::cout, "Différence (B \\ A)", diffBA);
    print(std::cout, "Différence symétrique (A Δ B)", sym);
    std::cout << "A inclus dans B : " << (aInB ? "oui" : "non") << "\n";
    std::cout << "B inclus dans A : " << (bInA ? "oui" : "non") << "\n";

    // Écriture optionnelle dans un fichier
    if (argc >= 4) {
        std::ofstream out(argv[3]);
        if (!out) {
            std::cerr << "Erreur : impossible d'écrire dans '" << argv[3] << "'\n";
            return 1;
        }
        print(out, "A", a);
        print(out, "B", b);
        print(out, "Union (A ∪ B)", uni);
        print(out, "Intersection (A ∩ B)", inter);
        print(out, "Différence (A \\ B)", diffAB);
        print(out, "Différence (B \\ A)", diffBA);
        print(out, "Différence symétrique (A Δ B)", sym);
        out << "A inclus dans B : " << (aInB ? "oui" : "non") << "\n";
        out << "B inclus dans A : " << (bInA ? "oui" : "non") << "\n";
        std::cout << "\nRésultats écrits dans '" << argv[3] << "'\n";
    }

    return 0;
}