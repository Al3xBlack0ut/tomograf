'''
Algorytm tomografii komputerowej (CT) polega na rekonstrukcji obrazu przekroju poprzecznego obiektu na podstawie pomiarów promieniowania przechodzącego przez ten obiekt pod różnymi kątami. W tym kodzie zaimplementowano algorytm do obliczania sinogramu.
'''

import numpy as np
import matplotlib.pyplot as plt
from PIL import Image
import pydicom
from pydicom.dataset import FileDataset
import datetime

obraz='tomograf/obrazy/'
obraz+='Shepp_logan'
obraz+='.jpg'

def bresenham(x0, y0, x1, y1):
    """Zwraca współrzędne pikseli na linii Bresenhama od (x0, y0) do (x1, y1)."""
    punkty = []
    dx = abs(x1 - x0)
    dy = abs(y1 - y0)
    x, y = x0, y0
    sx = 1 if x0 < x1 else -1
    sy = 1 if y0 < y1 else -1
    if dx > dy:
        blad = dx / 2.0
        while x != x1:
            punkty.append((x, y))
            blad -= dy
            if blad < 0:
                y += sy
                blad += dx
            x += sx
    else:
        blad = dy / 2.0
        while y != y1:
            punkty.append((x, y))
            blad -= dx
            if blad < 0:
                x += sx
                blad += dy
            y += sy
    punkty.append((x1, y1))
    return punkty

def sinogram(macierz, liczba_detektorow=180, krok=1.0, start=0, koniec=360):
    '''Oblicza sinogram w modelu równoległym dla zadanych kątów (Bresenham, bez rotacji obrazu).'''
    N, M = macierz.shape
    srodek_x, srodek_y = M // 2, N // 2
    katy = np.arange(start, koniec, krok)
    liczba_pomiarow = len(katy)
    sinogram = np.zeros((liczba_pomiarow, liczba_detektorow))
    max_offset = min(srodek_x, srodek_y) * 0.95
    for i, kat in enumerate(katy):
        theta = np.deg2rad(kat)
        # Wektor prostopadły do kierunku projekcji
        perp_x = -np.sin(theta)
        perp_y = np.cos(theta)
        # Dla każdego detektora wyznacz punkt na linii prostopadłej
        for d in range(liczba_detektorow):
            offset = ((d - liczba_detektorow // 2) / (liczba_detektorow // 2)) * max_offset
            # Punkt na linii prostopadłej
            x0 = srodek_x + offset * perp_x
            y0 = srodek_y + offset * perp_y
            # Wyznacz punkty na krawędziach obrazu wzdłuż kierunku projekcji
            # Start: przesunięcie od środka w kierunku -theta
            x_start = x0 - max_offset * np.cos(theta)
            y_start = y0 - max_offset * np.sin(theta)
            # Koniec: przesunięcie od środka w kierunku +theta
            x_end = x0 + max_offset * np.cos(theta)
            y_end = y0 + max_offset * np.sin(theta)
            # Bresenham od start do end
            linia = bresenham(int(round(x_start)), int(round(y_start)), int(round(x_end)), int(round(y_end)))
            wartosci = []
            for x, y in linia:
                if 0 <= x < M and 0 <= y < N:
                    wartosci.append(macierz[y, x])
            sinogram[i, d] = np.sum(wartosci)
    return sinogram


def rekonstrukcja(sinogram, rozmiar, liczba_detektorow=180, krok=1.0, start=0, koniec=360, prog_min=0.30, prog_max=0.97):
    '''Rekonstrukcja obrazu metodą backprojection (model równoległy, maskowanie, progowanie od dołu i góry, normalizacja).'''
    N, M = rozmiar
    srodek_x, srodek_y = M // 2, N // 2
    katy = np.arange(start, koniec, krok)
    assert sinogram.shape[0] == len(katy), f"Liczba wierszy sinogramu ({sinogram.shape[0]}) nie zgadza się z liczbą kątów ({len(katy)})! Upewnij się, że parametry są identyczne przy generowaniu sinogramu i rekonstrukcji."
    obraz = np.zeros((N, M), dtype=np.float32)
    max_offset = min(srodek_x, srodek_y) * 0.95
    for i, kat in enumerate(katy):
        theta = np.deg2rad(kat)
        perp_x = -np.sin(theta)
        perp_y = np.cos(theta)
        for d in range(liczba_detektorow):
            offset = ((d - liczba_detektorow // 2) / (liczba_detektorow // 2)) * max_offset
            x0 = srodek_x + offset * perp_x
            y0 = srodek_y + offset * perp_y
            x_start = x0 - max_offset * np.cos(theta)
            y_start = y0 - max_offset * np.sin(theta)
            x_end = x0 + max_offset * np.cos(theta)
            y_end = y0 + max_offset * np.sin(theta)
            linia = bresenham(int(round(x_start)), int(round(y_start)), int(round(x_end)), int(round(y_end)))
            if len(linia) == 0:
                continue
            wartosc = sinogram[i, d] / len(linia)
            for x, y in linia:
                if 0 <= x < M and 0 <= y < N:
                    obraz[y, x] += wartosc
    # Maskowanie kołowe (tylko obszar skanowania)
    Y, X = np.ogrid[:N, :M]
    mask = (X - srodek_x)**2 + (Y - srodek_y)**2 <= max_offset**2
    obraz[~mask] = 0

    # Progowanie od dołu i góry
    prog_min_val = prog_min * obraz.max() if obraz.max() > 0 else 0
    prog_max_val = prog_max * obraz.max() if obraz.max() > 0 else 255
    mask_min = obraz < prog_min_val
    mask_max = obraz > prog_max_val
    mask_mid = (~mask_min) & (~mask_max)
    obraz[mask_min] = 0
    obraz[mask_max] = 255

    # Przeskalowanie wartości w środku
    if prog_max_val > prog_min_val:
        obraz[mask_mid] = ((obraz[mask_mid] - prog_min_val) / (prog_max_val - prog_min_val) * 255)

    # Normalizacja
    obraz = obraz - obraz.min()
    if obraz.max() > 0:
        obraz = obraz / obraz.max() * 255
    return obraz.astype(np.uint8)


# --- DICOM ---
def zapisz_dicom(obraz, filename, imie_nazwisko, data_urodzenia, data_badania, komentarz):
    '''Zapisuje obraz numpy do pliku DICOM z metadanymi pacjenta.'''
    file_meta = pydicom.Dataset()
    file_meta.MediaStorageSOPClassUID = pydicom.uid.SecondaryCaptureImageStorage
    file_meta.MediaStorageSOPInstanceUID = pydicom.uid.generate_uid()
    file_meta.ImplementationClassUID = pydicom.uid.PYDICOM_IMPLEMENTATION_UID
    file_meta.TransferSyntaxUID = pydicom.uid.ImplicitVRLittleEndian

    ds = FileDataset(filename, {}, file_meta=file_meta, preamble=b"\0" * 128)
    ds.PatientName = imie_nazwisko
    ds.PatientBirthDate = data_urodzenia
    ds.StudyDate = data_badania
    ds.ContentDate = datetime.datetime.now().strftime('%d/%m/%Y')
    ds.Modality = "OT"
    ds.SeriesInstanceUID = pydicom.uid.generate_uid()
    ds.StudyInstanceUID = pydicom.uid.generate_uid()
    ds.FrameOfReferenceUID = pydicom.uid.generate_uid()
    ds.ImageComments = komentarz
    ds.Rows, ds.Columns = obraz.shape
    ds.SamplesPerPixel = 1
    ds.PhotometricInterpretation = "MONOCHROME2"
    ds.BitsAllocated = 8
    ds.BitsStored = 8
    ds.HighBit = 7
    ds.PixelRepresentation = 0
    ds.PixelData = obraz.tobytes()
    ds.is_little_endian = True
    ds.is_implicit_VR = True
    ds.save_as(filename)
    print(f"Zapisano plik DICOM: {filename}")
        

def odczytaj_dicom(filename):
    '''Odczytuje obraz i metadane z pliku DICOM.'''
    ds = pydicom.dcmread(filename)
    obraz = ds.pixel_array
    imie_nazwisko = ds.PatientName if 'PatientName' in ds else ''
    id_pacjenta = ds.PatientBirthDate if 'PatientBirthDate' in ds else ''
    data_badania = ds.StudyDate if 'StudyDate' in ds else ''
    komentarz = ds.ImageComments if 'ImageComments' in ds else ''
    return obraz, imie_nazwisko, id_pacjenta, data_badania, komentarz

# --- FILTROWANIE SINOGRAMU ---
def ram_lak_kernel(size):
    '''Tworzy kernel Ram-Lak do filtrowania sinogramu (splot).'''
    kernel = np.zeros(size)
    center = size // 2
    for k in range(size):
        n = k - center
        if n == 0:
            kernel[k] = 1
        elif n % 2 == 0:
            kernel[k] = 0
        else:
            kernel[k] = -4 / (np.pi ** 2 * n ** 2)
    return kernel

def filtruj_sinogram(sino, kernel_size=21):
    '''Filtruje sinogram za pomocą splotu z kernelem Ram-Lak.'''
    kernel = ram_lak_kernel(kernel_size)
    sino_filt = np.zeros_like(sino)
    for i in range(sino.shape[0]):
        sino_filt[i, :] = np.convolve(sino[i, :], kernel, mode='same')
    return sino_filt

def tomograf():
    '''Główna funkcja: odczyt obrazu, obliczenie sinogramu, rekonstrukcja, wizualizacja.'''
    with open(obraz, 'rb') as f:
        macierz = np.array(Image.open(f).convert('L'))

    liczba_detektorow = macierz.shape[0]
    start = 0
    koniec = 180
    krok = 1.0

    sinogram_data = sinogram(macierz, liczba_detektorow=liczba_detektorow, start=start, koniec=koniec, krok=krok)
    sinogram_filt = filtruj_sinogram(sinogram_data, kernel_size=21)
    obraz_rek = rekonstrukcja(sinogram_data, macierz.shape, liczba_detektorow=liczba_detektorow, start=start, koniec=koniec, krok=krok)
    obraz_rek_filt = rekonstrukcja(sinogram_filt, macierz.shape, liczba_detektorow=liczba_detektorow, start=start, koniec=koniec, krok=krok)

    wyswietl_wyniki(macierz, sinogram_data, obraz_rek, obraz_rek_filt)
    return obraz_rek_filt

def wyswietl_wyniki(macierz, sinogram_data, obraz_rek, obraz_rek_filt):
    '''Wyświetla wszystkie kluczowe obrazy i sinogramy.'''
    _, axs = plt.subplots(1, 4, figsize=(20, 5))
    axs[0].imshow(macierz, cmap='gray')
    axs[0].set_title('Obraz wejściowy')
    axs[0].axis('off')

    axs[1].imshow(sinogram_data.T, cmap='gray', aspect='auto')
    axs[1].set_title('Sinogram (bez filtra)')
    axs[1].set_xlabel('Kąt [index]')
    axs[1].set_ylabel('Detektor [index]')
    axs[1].axis('auto')

    axs[2].imshow(obraz_rek, cmap='gray')
    axs[2].set_title('Rekonstrukcja\nbez filtra\n')
    axs[2].axis('off')

    axs[3].imshow(obraz_rek_filt, cmap='gray')
    axs[3].set_title('Rekonstrukcja\nz filtrem\n')
    axs[3].axis('off')

    plt.tight_layout()
    plt.show()

def dicom_test():
    '''Funkcja do testowania zapisu i odczytu DICOM. Używa obrazu zrekonstruowanego z tomografii.'''

    imie_nazwisko = input("Podaj imię i nazwisko pacjenta: ")
    data_urodzenia = input("Podaj datę urodzenia pacjenta (RRRRMMDD): ")
    data_badania = input("Podaj datę badania (RRRRMMDD): ")
    komentarz = input("Podaj komentarz: ")

    obraz_rek = tomograf()
    zapisz_dicom(obraz_rek, "obraz_zrekonstruowany.dcm", imie_nazwisko, data_urodzenia, data_badania, komentarz)

    obraz_dcm, imie, ur, bad, kom = odczytaj_dicom("obraz_zrekonstruowany.dcm")
    print("Odczytano z DICOM:")
    print(f"Pacjent: {imie}")
    print(f"data urodzenia: {ur}")
    print(f"Data badania: {bad}")
    print(f"Komentarz: {kom}")
    plt.figure()
    plt.imshow(obraz_dcm, cmap='gray')
    plt.title('Obraz z pliku DICOM')
    plt.axis('off')
    plt.show()

if __name__ == "__main__":
    tomograf()  # rekonstrukcja i wizualizacja
    #dicom_test()      # pełny test DICOM
