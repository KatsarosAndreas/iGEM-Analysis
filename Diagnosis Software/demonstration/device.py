import tkinter as tk
from tkinter import ttk
import pickle
import numpy as np
import os

class SepsisDevice:
    def __init__(self, root):
        self.root = root
        self.root.title("Sepsis Detection Device")
        self.root.geometry("800x600")
        self.root.configure(bg='black')
        
        self.mir150_range = (-0.105397, 0.109628)
        self.mir486_range = (-0.153115, -0.083406)
        
        self.load_models()
        
        self.setup_display()
        
    def load_models(self):
        """Load the trained models, scalers, and configurations"""
        data_path = os.path.join('..', 'data')
        
        with open(os.path.join(data_path, 'sepsis_model.pkl'), 'rb') as f:
            self.sepsis_model = pickle.load(f)
        with open(os.path.join(data_path, 'sepsis_scaler.pkl'), 'rb') as f:
            self.sepsis_scaler = pickle.load(f)
            
        with open(os.path.join(data_path, 'gram_model.pkl'), 'rb') as f:
            self.gram_model = pickle.load(f)
        with open(os.path.join(data_path, 'gram_scaler.pkl'), 'rb') as f:
            self.gram_scaler = pickle.load(f)
            
        with open(os.path.join(data_path, 'sofa_model.pkl'), 'rb') as f:
            self.sofa_model = pickle.load(f)
        with open(os.path.join(data_path, 'sofa_scaler.pkl'), 'rb') as f:
            self.sofa_scaler = pickle.load(f)
            
        print("All models loaded successfully!")
        
    def setup_display(self):
        """Create an OLED-style display interface"""
        
        display_frame = tk.Frame(self.root, bg='black', relief='raised', bd=5)
        display_frame.pack(fill='both', expand=True, padx=20, pady=20)
        
        title_label = tk.Label(display_frame, text="SEPSIS DETECTION DEVICE", 
                              font=('Courier New', 18, 'bold'), 
                              fg='cyan', bg='black')
        title_label.pack(pady=10)
        
        separator1 = tk.Label(display_frame, text="="*50, 
                             font=('Courier New', 10), 
                             fg='cyan', bg='black')
        separator1.pack()
        
        input_frame = tk.Frame(display_frame, bg='black')
        input_frame.pack(fill='x', padx=20, pady=20)
        
        mir150_label = tk.Label(input_frame, text="miR-150-5p Level:", 
                               font=('Courier New', 12, 'bold'), 
                               fg='lime', bg='black')
        mir150_label.pack(anchor='w')
        
        self.mir150_var = tk.DoubleVar(value=0.0)
        self.mir150_slider = tk.Scale(input_frame, from_=self.mir150_range[0], to=self.mir150_range[1],
                                     resolution=0.001, orient='horizontal', length=600,
                                     variable=self.mir150_var, command=self.update_prediction,
                                     font=('Courier New', 10), fg='lime', bg='black', 
                                     highlightbackground='black', troughcolor='darkgreen',
                                     activebackground='green')
        self.mir150_slider.pack(fill='x', pady=(5, 15))
        
        mir486_label = tk.Label(input_frame, text="miR-486-5p Level:", 
                               font=('Courier New', 12, 'bold'), 
                               fg='lime', bg='black')
        mir486_label.pack(anchor='w')
        
        self.mir486_var = tk.DoubleVar(value=-0.118)
        self.mir486_slider = tk.Scale(input_frame, from_=self.mir486_range[0], to=self.mir486_range[1],
                                     resolution=0.001, orient='horizontal', length=600,
                                     variable=self.mir486_var, command=self.update_prediction,
                                     font=('Courier New', 10), fg='lime', bg='black',
                                     highlightbackground='black', troughcolor='darkgreen',
                                     activebackground='green')
        self.mir486_slider.pack(fill='x', pady=(5, 15))
        
        separator2 = tk.Label(display_frame, text="="*50, 
                             font=('Courier New', 10), 
                             fg='cyan', bg='black')
        separator2.pack()
        
        output_frame = tk.Frame(display_frame, bg='black')
        output_frame.pack(fill='both', expand=True, padx=20, pady=20)
        
        output_title = tk.Label(output_frame, text="DIAGNOSIS RESULT:", 
                               font=('Courier New', 14, 'bold'), 
                               fg='yellow', bg='black')
        output_title.pack(pady=(0, 10))
        
        self.result_text = tk.Text(output_frame, height=8, width=70,
                                  font=('Courier New', 12, 'bold'),
                                  fg='white', bg='black', 
                                  relief='sunken', bd=2,
                                  wrap='word', state='disabled')
        self.result_text.pack(fill='both', expand=True)
        
        self.status_label = tk.Label(display_frame, text="● READY", 
                                    font=('Courier New', 10, 'bold'), 
                                    fg='green', bg='black')
        self.status_label.pack(pady=5)
        
        self.update_prediction()
        
    def predict_sepsis(self, mir150, mir486):
        """Make sepsis prediction and return probability"""
        X = np.array([[mir150, mir486]])
        X_scaled = self.sepsis_scaler.transform(X)
        
        prob = self.sepsis_model.predict_proba(X_scaled)[0][1]
        return prob * 100
    
    def predict_gram_negative(self, mir150, mir486):
        """Make gram-negative bacteria prediction"""
        X = np.array([[mir150, mir486]])
        X_scaled = self.gram_scaler.transform(X)
        
        prediction = self.gram_model.predict(X_scaled)[0]
        return prediction
    
    def predict_sofa_score(self, mir150, mir486):
        """Make SOFA score prediction"""
        X = np.array([[mir150, mir486]])
        X_scaled = self.sofa_scaler.transform(X)
        
        prediction = self.sofa_model.predict(X_scaled)[0]
        return prediction
    
    def update_prediction(self, *args):
        """Update the prediction display based on current slider values"""
        self.status_label.config(text="● ANALYZING", fg='orange')
        self.root.update()
        
        mir150 = self.mir150_var.get()
        mir486 = self.mir486_var.get()
        
        sepsis_prob = self.predict_sepsis(mir150, mir486)
        
        self.result_text.config(state='normal')
        self.result_text.delete(1.0, tk.END)
        
        if sepsis_prob < 80:
            result = f"Sepsis probability: {sepsis_prob:.1f}%"
            color = 'lime' if sepsis_prob < 50 else 'yellow'
            
            self.result_text.insert(tk.END, result)
            self.result_text.config(fg=color)
            
        else:
            gram_prediction = self.predict_gram_negative(mir150, mir486)
            sofa_score = self.predict_sofa_score(mir150, mir486)
            
            gram_result = "yes" if gram_prediction == 1 else "no"
            
            result = (f"Sepsis: yes, "
                     f"gram-negative bacteria: {gram_result}, "
                     f"SOFA score: {sofa_score}")
            
            self.result_text.insert(tk.END, result)
            self.result_text.config(fg='red')
        
        self.result_text.insert(tk.END, f"\n\n")
        self.result_text.insert(tk.END, f"Input Values:\n")
        self.result_text.insert(tk.END, f"  miR-150-5p: {mir150:.6f}\n")
        self.result_text.insert(tk.END, f"  miR-486-5p: {mir486:.6f}\n")
        self.result_text.insert(tk.END, f"\nSepsis Probability: {sepsis_prob:.2f}%")
        
        self.result_text.config(state='disabled')
        
        self.status_label.config(text="● COMPLETE", fg='green')

def main():
    root = tk.Tk()
    app = SepsisDevice(root)
    root.mainloop()

if __name__ == "__main__":
    main()