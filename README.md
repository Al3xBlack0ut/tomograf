# Tomograf komputerowy – symulacja i rekonstrukcja (Python)

**Autor:** Aleks Czarnecki

---

## Opis projektu

Projekt przedstawia kompletną symulację tomografu komputerowego w modelu równoległym, wraz z rekonstrukcją obrazów, analizą jakości oraz obsługą formatu DICOM. Całość została zrealizowana w języku Python i zaprezentowana w formie interaktywnego notatnika Jupyter.

- **Model równoległy tomografu** – promienie dla danego kąta są równoległe i przesuwane poprzecznie względem środka obrazu
- **Generowanie sinogramu** – symulacja odczytów detektorów dla różnych kątów
- **Rekonstrukcja obrazu** – metoda backprojection, maskowanie, progowanie, normalizacja
- **Filtrowanie sinogramu** – filtr Ram-Lak
- **Analiza wpływu parametrów** – liczba detektorów, liczba skanów, rozpiętość układu
- **Eksperymenty i wizualizacje** – wykresy RMSE, podgląd etapów rekonstrukcji
- **Obsługa DICOM** – zapis i odczyt obrazów z metadanymi pacjenta

---

## Zastosowane technologie
- Python 3.14+
- NumPy
- Matplotlib
- Pillow
- pydicom
- ipywidgets
- Jupyter Notebook / VS Code

---

## Struktura projektu

```
tomograf/
├── raport_tomograf.ipynb   # Interaktywny raport i eksperymenty
├── tomograf.py             # Funkcje i klasy do symulacji
├── obrazy/                 # Przykładowe obrazy wejściowe
```

---

## Uruchomienie projektu

1. Sklonuj repozytorium:
   ```bash
   git clone <adres_repozytorium>
   cd tomograf
   ```
2. Zainstaluj wymagane biblioteki:
   ```bash
   pip install numpy matplotlib pillow pydicom ipywidgets IPython
   ```
3. Otwórz plik `raport_tomograf.ipynb` w Jupyter Notebook lub VS Code.
4. Wykonuj kolejne komórki, aby przeprowadzić symulację, rekonstrukcję i eksperymenty.

---

## Przykładowe eksperymenty

- **Wpływ liczby detektorów na jakość rekonstrukcji**  
  Analiza RMSE dla różnych wartości (90–720)
- **Wpływ liczby skanów**  
  Analiza RMSE dla różnych wartości (90–720)
- **Wpływ rozpiętości układu**  
  Badanie wpływu parametru `l` (ekwiwalent 45–270°)
- **Porównanie rekonstrukcji z filtrowaniem i bez**  
  Weryfikacja działania filtra Ram-Lak
- **Zapis i odczyt DICOM**  
  Test zapisu obrazu z metadanymi pacjenta

---

## Wyniki i wnioski

- Największy wpływ na jakość rekonstrukcji ma liczba skanów (kątów projekcji)
- Liczba detektorów powinna być dobierana ostrożnie, aby nie wprowadzać aliasingu
- Filtrowanie sinogramu (Ram-Lak) znacząco poprawia jakość obrazu
- Parametr rozpiętości układu `l` należy dobierać eksperymentalnie
- Projekt realizuje pełny pipeline tomografii komputerowej: od generowania sinogramu, przez rekonstrukcję, po zapis DICOM

---
