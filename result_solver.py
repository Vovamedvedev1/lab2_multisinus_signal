import sys
from mw import Ui_MW_Dialog
from ResultWindow import Ui_ResultWindow
from garmonic_signal import Ui_GarmonicSignal
from PyQt6.QtCore import Qt, QTimer, QElapsedTimer, QThread, pyqtSignal
from PyQt6.QtWidgets import QDialog, QFileDialog, QMessageBox, QApplication, QTableWidgetItem, QHeaderView, QSizePolicy, QVBoxLayout, QProgressDialog
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
import numpy as np
import matplotlib.pyplot as plt
from sympy import symbols, simplify, fraction, expand, solve, N, re, im, Abs, Poly, nsimplify, cancel, arg
from sympy.parsing.sympy_parser import parse_expr

def get_matrix(x, y, delta_t):
    all_null = lambda lst: all(list(map(lambda element: True if abs(element) <= 10 ** (-7) else False, lst)))
    n = len(y)
    G = [[0] * n, y.tolist()]
    G[0][0], count, m = 1, 2, 1
    while not all_null(G[-1]):
        G.append([G[-2][i + 1] / G[-2][0] - G[-1][i + 1] / G[-1][0] if i < n - m else 0 for i in range(n)])
        count, m = count + 1, m + 1
    print("------------ Count = ", count)
    z = symbols('z')
    drob_str = f"{G[1][0]}"
    for i in range(2, count):
        drob_str += f"/(1+{G[i][0]}*z**(-1)"
    drob_str += (")" * (count - 2))
    expr = parse_expr(drob_str, transformations='all')   
    print("-------", 1)     
    numerator, denominator = fraction(simplify(expr))
    coef_num, coef_den = numerator.as_poly(z).LC(), denominator.as_poly(z).LC()
    numerator, denominator = N(numerator / coef_num), N(denominator / coef_den)
    print("Нормализованный числитель:", numerator)
    print("Нормализованный знаменатель:", denominator)
    solutions = Poly(denominator, z).nroots()
    print("------- Корни найдены")
    real_roots, complex_roots = [], []
    real_roots = [str(root) for root in solutions if root.is_real]
    complex_roots = [str(root) for root in solutions if not root.is_real]
    w = [float(arg(root).evalf() / delta_t) for root in complex_roots[1::2]]
    print("Действительные корни:", real_roots)
    print("Комплексные корни:", complex_roots)
    print("Аргументы комплекных чисел: ", w)
    print(len(y), "          ", 1 + 2 * int((count - 4) / 4))
    expected_size = 1 + 2 * int((count - 4) / 4)
    M = []
    for i in range(expected_size):  
        M_i = [1, ] 
        for w_j in w:
            M_i.append(np.sin(float(x[i] * w_j)))
            M_i.append(np.cos(float(x[i] * w_j)))
        M.append(M_i)
    M = np.array(M)
    S = np.linalg.solve(M, y[:expected_size])
    print(S)
    nu, A, B = S[0], S[1:len(S):2], S[2:len(S):2]
    C = [np.sqrt(k**2 + l**2) for k, l in zip(A, B)]
    fi = [np.atan(l / k) for k, l in zip(A, B)]
    print("Смещение: ", nu)
    print("C = ", C)
    print("Начальные фазы = ", fi)
    return int((count - 4) / 4), G, numerator, denominator, w, fi, nu, C, real_roots, complex_roots


class MainWindowController(QDialog, Ui_MW_Dialog):
    def __init__(self, parent = None):
        super().__init__(parent)
        self.setupUi(self)
        self.get_plot_signal_button.clicked.connect(self.get_plot_signal)
        self.get_identification_signal_button.clicked.connect(self.get_identification_signal)

    def get_plot_signal(self):
        try:
            signal_str = self.input_signal.text()
            function_signal = eval(f"lambda t: {self.input_signal.text().replace("sin", "np.sin")}")
        except Exception as e:
            QMessageBox.critical(None, "Ошибка", "Некорректно заданный сигнал!")
            return
        try:
            self.t_max, self.delta_t = float(self.input_t_max.text()), float(self.input_delta_t.text())
            if self.t_max <= 0 or self.delta_t <= 0:
                raise ValueError("Некорректно заданные параметры дискретизации!")
        except Exception as e:
            QMessageBox.critical(None, "Ошибка", "Некорректно заданные параметры дискретизации!")
            return
        self.x_signal = np.arange(0, self.t_max + self.delta_t, self.delta_t)
        try:
            self.y_signal = function_signal(self.x_signal)
        except Exception as e:
            QMessageBox.critical(None, "Ошибка", "Некорректно заданный сигнал!")
            return
        x_plot = np.linspace(0, self.t_max, 100000)
        try:
            y_plot = function_signal(x_plot)
        except Exception as e:
            QMessageBox.critical(None, "Ошибка", "Некорректно заданный сигнал!")
            return
        fig, ax = plt.subplots(figsize=(10, 8))
        ax.plot(x_plot, y_plot, color = 'blue')
        ax.scatter(self.x_signal, self.y_signal, color = 'red')
        ax.set_xlabel("t")
        ax.set_ylabel("Y(t)")
        ax.set_title(f"Y(t) = {signal_str}")
        ax.grid(True)
        fig.tight_layout()
        canvas = FigureCanvas(fig)
        if self.signal_plot_label.layout() is not None:
            while self.signal_plot_label.layout().count():
                child = self.signal_plot_label.layout().takeAt(0)
                if child.widget():
                    child.widget().deleteLater()
        if self.signal_plot_label.layout() is None:
            self.signal_plot_label.setLayout(QVBoxLayout())
        self.signal_plot_label.layout().addWidget(canvas)
        canvas.draw()

    def get_identification_signal(self):
        try:
            count_garmonics, G, numerator, denominator, w, fi, nu, C, real_roots, complex_roots = get_matrix(self.x_signal, self.y_signal, self.delta_t)
            dialog = ResultWindowController(self, count_garmonics, G, numerator, denominator, w, fi, nu, C, self.t_max, real_roots, complex_roots) 
            result = dialog.exec()
        except Exception as e:
            QMessageBox.critical(None, "Ошибка", "Не удалось получить модель сигнала!")


class ResultWindowController(QDialog, Ui_ResultWindow):
    def __init__(self, parent, count_garmonics, m_idetificator, numerator, denominator, w, fi, nu, C, t_max, real_roots, complex_roots):
        super().__init__(parent)
        self.setupUi(self)
        self.count_garmonics = count_garmonics
        self.m_idetificator = m_idetificator
        self.numerator = numerator
        self.denominator = denominator
        self.w = w
        self.fi = fi
        self.nu = nu
        self.C = C
        self.t_max = t_max
        self.fill_matrix_table()
        self.result_signal_str = f"{self.nu:.5f}"
        for i in range(len(w)):
            self.result_signal_str += f"+{self.C[i]:.5f}*sin({self.w[i]:.5f}*t+{self.fi[i]:.5f})"
        self.result_signal_label.setText(self.result_signal_str)
        self.num_label.setPlainText(str(numerator))
        self.denum_label.setPlainText(str(denominator))
        self.rk_label.setPlainText("; ".join(real_roots))
        self.ck_label.setPlainText("; ".join(complex_roots))
        self.garmonic_signal_button.clicked.connect(self.garmonic_signal)
        self.result_signal_button.clicked.connect(self.result_signal)

    def fill_matrix_table(self):
        matrix = self.m_idetificator
        if hasattr(matrix, 'shape'):  
            data = matrix
        else:
            data = np.array(matrix)
        if data.ndim == 1:
            rows, cols = len(data), 1
            data = data.reshape(-1, 1)
        else:
            rows, cols = data.shape
        self.matrix_idetificator.setRowCount(rows)
        self.matrix_idetificator.setColumnCount(cols)        
        for i in range(rows):
            for j in range(cols):
                value = data[i, j]
                if isinstance(value, (int, np.integer)):
                    text = str(value)
                elif isinstance(value, (float, np.floating)):
                    text = f"{value:.6f}"
                elif np.iscomplexobj(value):
                    text = f"{value.real:.4f} {value.imag:+.4f}j"
                else:
                    text = str(value)    
                item = QTableWidgetItem(text)
                item.setTextAlignment(0x0084)  
                self.matrix_idetificator.setItem(i, j, item)        
        self.matrix_idetificator.resizeColumnsToContents()

    def garmonic_signal(self):
        dialog = GarmonicSignalController(self, self.count_garmonics, self.w, self.fi, self.C, self.t_max) 
        result = dialog.exec()

    def result_signal(self):
        dialog = ResultSignalController(self, self.count_garmonics, self.w, self.fi, self.C, self.nu, self.t_max, self.result_signal_str) 
        result = dialog.exec()

class GarmonicSignalController(QDialog, Ui_GarmonicSignal):
    def __init__(self, parent, count_garmonics, w, fi, C, t_max):
        super().__init__(parent)
        self.setupUi(self)
        t = np.linspace(0, t_max, 10000)
        y = np.zeros(10000)
        if count_garmonics == 1:
            fig, axes = plt.subplots(1, 1, figsize=(10, 6))
            axes = [axes] 
        else:
            fig, axes = plt.subplots(count_garmonics, 1, figsize=(10, 3 * count_garmonics))
        for i in range(count_garmonics):
            y =  C[i] * np.sin(w[i] * t + fi[i])
            axes[i].plot(t, y, color = 'blue')
            axes[i].set_title(f"Y(t) = {C[i]:.5f}*sin({w[i]:.5f}*t+{fi[i]:.5f})")
            axes[i].grid(True)
        fig.tight_layout()
        canvas = FigureCanvas(fig)
        if self.garmonic_signal_label.layout() is None:
            self.garmonic_signal_label.setLayout(QVBoxLayout())
        self.garmonic_signal_label.layout().addWidget(canvas)
        canvas.draw()

class ResultSignalController(QDialog, Ui_GarmonicSignal):
    def __init__(self, parent, count_garmonics, w, fi, C, nu, t_max, result_siganl_str):
        super().__init__(parent)
        self.setupUi(self)
        t = np.linspace(0, t_max, 10000)
        y = np.zeros(10000)
        fig, ax = plt.subplots(figsize=(10, 8))
        for i in range(10000):
            y[i] = nu
            for j in range(count_garmonics):
                y[i] +=  C[j] * np.sin(float(w[j] * t[i] + fi[j]))
        ax.plot(t, y, color = 'blue')
        ax.set_xlabel("t")
        ax.set_ylabel("Y(t)")
        ax.set_title(f"Y(t) = {result_siganl_str})")
        ax.grid(True)
        fig.tight_layout()
        canvas = FigureCanvas(fig)
        if self.garmonic_signal_label.layout() is None:
            self.garmonic_signal_label.setLayout(QVBoxLayout())
        self.garmonic_signal_label.layout().addWidget(canvas)
        canvas.draw()


if __name__ == "__main__":
    app = QApplication(sys.argv)
    app.setStyle("Fusion")
    dialog = MainWindowController()
    dialog.show()
    sys.exit(app.exec())
