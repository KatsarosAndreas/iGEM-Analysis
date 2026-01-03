"""
Sepsis Detection Server
Receives two miRNA measurements from ESP32 client and returns diagnosis string
"""

from flask import Flask, request, jsonify
import pickle
import numpy as np
import os
import logging
from werkzeug.serving import WSGIRequestHandler

# Configure logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

app = Flask(__name__)

class SepsisPredictor:
    def __init__(self):
        self.models_loaded = False
        self.load_models()
        
    def load_models(self):
        """Load the trained models, scalers, and configurations"""
        try:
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
                
            self.models_loaded = True
            logger.info("All models loaded successfully!")
            
        except Exception as e:
            logger.error(f"Error loading models: {e}")
            self.models_loaded = False
            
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
    
    def get_diagnosis(self, mir150, mir486):
        """Generate diagnosis string based on miRNA values"""
        if not self.models_loaded:
            return "Error: Models not loaded"
            
        try:
            sepsis_prob = self.predict_sepsis(mir150, mir486)
            
            if sepsis_prob < 80:
                return f"Sepsis: {sepsis_prob:.1f}%"
            else:
                gram_prediction = self.predict_gram_negative(mir150, mir486)
                sofa_score = self.predict_sofa_score(mir150, mir486)
                
                gram_result = "yes" if gram_prediction == 1 else "no"
                
                return f"Sepsis: yes, gram-negative: {gram_result}, SOFA: {sofa_score}"
                
        except Exception as e:
            logger.error(f"Prediction error: {e}")
            return "Error: Prediction failed"

# Initialize predictor
predictor = SepsisPredictor()

@app.route('/diagnose', methods=['POST'])
def diagnose():
    """Main endpoint for receiving miRNA measurements and returning diagnosis"""
    try:
        # Get JSON data from request
        data = request.get_json()
        
        if not data:
            return "Error: No JSON data received", 400
            
        # Extract peak values (miRNA measurements)
        peak_a = data.get('peakA')
        peak_b = data.get('peakB')
        
        if peak_a is None or peak_b is None:
            return "Error: Missing peakA or peakB", 400
            
        # Convert peak values to float (remove units if present)
        try:
            # Handle different formats: "12.345m", "0.000123a", etc.
            mir150_str = str(peak_a).replace('m', '').replace('a', '').replace('n', '').replace('u', '')
            mir486_str = str(peak_b).replace('m', '').replace('a', '').replace('n', '').replace('u', '')
            
            mir150 = float(mir150_str)
            mir486 = float(mir486_str)
            
        except ValueError as e:
            logger.error(f"Error converting peak values: {e}")
            return "Error: Invalid peak values", 400
            
        # Log received values
        logger.info(f"Received values - miR-150: {mir150}, miR-486: {mir486}")
        
        # Get diagnosis
        diagnosis = predictor.get_diagnosis(mir150, mir486)
        
        logger.info(f"Diagnosis: {diagnosis}")
        
        # Return diagnosis as plain text (for ESP32 display)
        return diagnosis
        
    except Exception as e:
        logger.error(f"Server error: {e}")
        return "Error: Server error", 500

@app.route('/health', methods=['GET'])
def health_check():
    """Health check endpoint"""
    status = "OK" if predictor.models_loaded else "Models not loaded"
    return jsonify({
        "status": status,
        "models_loaded": predictor.models_loaded
    })

@app.route('/', methods=['GET'])
def root():
    """Root endpoint with basic info"""
    return jsonify({
        "service": "Sepsis Detection Server",
        "version": "1.0",
        "endpoints": {
            "/diagnose": "POST - Send miRNA measurements for diagnosis",
            "/health": "GET - Check server health"
        }
    })

if __name__ == '__main__':
    # Make Flask less verbose
    WSGIRequestHandler.protocol_version = "HTTP/1.1"
    
    # Run the server
    print("Starting Sepsis Detection Server...")
    print("Endpoints:")
    print("  POST /diagnose - Main diagnosis endpoint")
    print("  GET /health - Health check")
    print("  GET / - Server info")
    
    app.run(
        host='0.0.0.0',  # Accept connections from any IP
        port=5000,       # Default port
        debug=False,     # Set to True for development
        threaded=True    # Handle multiple requests
    )