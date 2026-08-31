import tkinter as tk
from tkinter import ttk, messagebox
from .WordsAlgebra import qAlg
import re

class finite_stack():
    def __init__(self, length = 0):
        if (length >= 0):
            self.length = length
        else:
            raise ValueError("The input length is meaningless.")
        self.value = []
    
    def push(self, x):
        self.value.append(x)
        self.check()

    def get(self):
        if self.value:
            return self.value.pop()
        else:
            return None
        
    def check(self):
        if (len(self.value) > self.length):
            self.value = self.value[self.length//2:]
    
class MathTextCalculator:
    def __init__(self, root):
        self.root = root
        self.root.title("MathTextCalculator")
        self.root.minsize(480, 400)

        self.root.grid_rowconfigure(1, weight = 1)
        self.root.grid_columnconfigure(1, weight = 1)

        self.input_datum = {}
        self.text_history = finite_stack(length = 1000)
        
        self.create_widgets()
        
    def create_widgets(self):
        self.info_frame = ttk.LabelFrame(self.root, text = "Datum setting ")
        self.info_frame.grid(row = 0, column= 0, pady = 10, padx = 10)

        self.datum_label = ttk.Label(self.info_frame, text = "LieType or CartanMartix: ")
        self.datum_label.grid(row = 0, column= 0, padx = 5, pady = 5)
        self.datum_entry = ttk.Entry(self.info_frame, validate ="focusout", validatecommand = self.check_input)
        self.datum_entry.grid(row = 1, column = 0, padx = 5, pady = 5)

        self.butt_frame = ttk.Frame(self.root)
        self.butt_frame.grid(row = 0, column= 1, pady = 10)


        self.undo_button = ttk.Button(self.butt_frame, text = "Undo", command = self.revert_text)
        self.undo_button.grid(row = 0, column = 0, padx = 5)
        self.change_button = ttk.Button(self.butt_frame, text = "Change", command = self.change_text)
        self.change_button.grid(row = 0, column = 1, padx = 5)

        self.math_text = tk.Text(self.root, width = 60, height = 20)
        self.math_text.grid(row = 1, column = 0, columnspan = 2, sticky="nsew", padx = 5)
        
    def check_input(self):
        text = self.datum_entry.get()
        text = text.translate(str.maketrans("", "", " \n\t\r"))
        try:
            if re.match(r"[A-G]\d+", text):
                self.alg = qAlg(LieType = text)
                self.input_datum["LieType"] = text
            elif re.match(r"\[(\[{1}(-?\d+,?)+\]{1},?)+\]", text): 
                # or use ast.literal_eval(text) and isinstance(text, list)
                self.alg = qAlg(CartanMatrix = eval(text))
                self.input_datum["CartanMatrix"] = text
            else:
                raise ValueError("Input text for datum setting should be string for LieType or CartanMatrix, e.g., A3 or [[2, -1], [-1, 2]].")
        except ValueError as e:
            messagebox.showerror("Error", str(e))

        return True
    
    def change_text(self):
        if not any(self.input_datum.values()):
            messagebox.showerror("Error", "Datum of the algebra need to be setted!")
        text = self.math_text.get("1.0", tk.END)
        self.text_history.push(text)
        self.math_text.delete("1.0", tk.END)
        self.math_text.insert("1.0", str(self.alg.change(text)))

    def revert_text(self):
        self.math_text.delete("1.0", tk.END)
        text = self.text_history.get()
        if text != None:
            self.math_text.insert("1.0", text)
    


def main():
    root = tk.Tk()
    app = MathTextCalculator(root)
    root.mainloop()

if __name__ == "__main__":
    main()